"""The sbatch plan, with stand-ins for the SLURM commands: walltimes as SLURM reads them,
account and QOS only when they are unambiguous, and arrays split so that no submission
goes over MaxArraySize or MaxSubmitJobs."""

import json
import os
import re
import subprocess
import sys
import time
from argparse import Namespace

import pytest

from printe.grid import slurm_introspect as si
from printe.grid import slurm_sbatch as sb
from printe.grid.grid_utils import write_slurm_array_script


@pytest.mark.parametrize("text, minutes", [
    ("1-12", 36 * 60), ("1-12:30", 36 * 60 + 30), ("1-12:30:15", 36 * 60 + 31),
    ("2-0", 2 * 1440), ("1-00:00:00", 1440), ("36:00:00", 36 * 60), ("90", 90),
    ("90:30", 91), ("0:30", 1),
])
def test_slurm_time_formats(text, minutes):
    # SLURM: minutes, minutes:seconds, hours:minutes:seconds, days-hours,
    # days-hours:minutes, days-hours:minutes:seconds
    assert si._time_to_minutes(text) == (minutes, False)


def _request(**kw):
    base = dict(threads=4, n_combos=7, job_name="printe_grid", outdir="slurm_logs",
                partition=None, account=None, qos=None, cpus_per_task=None, mem=None,
                time="24:00:00", pack="off", combos_per_node=None, max_concurrent=None,
                use_logical_cpus=False, no_probe=False, probe_timeout=5)
    base.update(kw)
    return sb.SbatchRequest(**base)


def test_a_days_hours_walltime_is_requested_as_such():
    plan = sb.plan_sbatch(si.ClusterProfile(slurm_available=True), _request(time="1-12"))
    assert "#SBATCH --time=36:00:00" in plan.directives


# ---- stand-ins for the SLURM commands -----------------------------------------------------------

def _stand_ins(tmp_path, monkeypatch, assoc="", config="", max_submit=None):
    """sacctmgr prints the association lines given, scontrol show config the config text;
    sinfo knows no partition. sbatch and squeue keep a queue in queue.json: sbatch refuses a
    submission that would put more than max_submit tasks in the queue, and squeue lists a
    job's tasks for two checks, then the job has left the queue."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    py = sys.executable
    scripts = {
        "sacctmgr": f"#!/bin/bash\ncat <<'EOF'\n{assoc}\nEOF\n",
        "scontrol": f"#!/bin/bash\n[[ $1 == show && $2 == config ]] || exit 1\n"
                    f"cat <<'EOF'\n{config}\nEOF\n",
        "sinfo": "#!/bin/bash\nexit 1\n",
        "sbatch": f"""#!{py}
import json, re, sys
from pathlib import Path
q = Path({str(tmp_path / 'queue.json')!r})
state = json.loads(q.read_text()) if q.exists() else {{"queue": {{}}, "calls": [], "next": 100}}
args = " ".join(sys.argv[1:])
array = re.search(r"--array=(\\d+)-(\\d+)", args) or re.search(
    r"#SBATCH --array=(\\d+)-(\\d+)", Path(sys.argv[-1]).read_text())
first, last = map(int, array.groups())
base = re.search(r"BASE=(\\d+)", args)
n = last - first + 1
queued = sum(job["tasks"] for job in state["queue"].values())
limit = {max_submit!r}
if limit is not None and queued + n > limit:
    sys.exit("sbatch: error: QOSMaxSubmitJobPerUserLimit")
jid = str(state["next"])
state["next"] += 1
state["queue"][jid] = {{"tasks": n, "checks": 2}}
state["calls"].append([base.group(1) if base else "0", f"{{first}}-{{last}}", queued + n])
q.write_text(json.dumps(state))
print(jid + ";cluster" if "--parsable" in args else "Submitted batch job " + jid)
""",
        "squeue": f"""#!{py}
import json, sys
from pathlib import Path
q = Path({str(tmp_path / 'queue.json')!r})
state = json.loads(q.read_text())
jid = sys.argv[sys.argv.index("-j") + 1]
job = state["queue"].get(jid)
if job is None:
    sys.exit("slurm_load_jobs error: Invalid job id specified")
if job["checks"]:
    job["checks"] -= 1
    print("\\n".join(f"{{jid}}_{{i}}" for i in range(job["tasks"])))
else:
    del state["queue"][jid]
q.write_text(json.dumps(state))
""",
    }
    for name, text in scripts.items():
        (bindir / name).write_text(text)
        (bindir / name).chmod(0o755)
    monkeypatch.setenv("PATH", f"{bindir}:{os.environ['PATH']}")
    monkeypatch.setenv("USER", "tester")
    return bindir


def _directives(profile, **kw):
    return sb.plan_sbatch(profile, _request(**kw)).directives


@pytest.mark.parametrize("assoc, account, qos", [
    ("lab|normal,long|normal|", "lab", "normal"),
    ("lab|normal,long||", "lab", None),
    ("lab|normal|normal|\nlab|normal,gpu|normal|", "lab", "normal"),
    ("lab|normal|normal|\nother|high|high|", None, None),
], ids=["one_association", "no_default_qos", "one_account_two_partitions", "two_accounts"])
def test_account_and_qos_only_when_unambiguous(tmp_path, monkeypatch, assoc, account, qos):
    _stand_ins(tmp_path, monkeypatch, assoc=assoc)
    d = _directives(si.probe_cluster(None, timeout_s=5))
    accounts = [x for x in d if x.startswith("#SBATCH --account=")]
    qoses = [x for x in d if x.startswith("#SBATCH --qos=")]
    assert accounts == ([f"#SBATCH --account={account}"] if account else [])
    assert qoses == ([f"#SBATCH --qos={qos}"] if qos else [])


def test_the_users_account_and_qos_win(tmp_path, monkeypatch):
    _stand_ins(tmp_path, monkeypatch, assoc="lab|normal|normal|\nother|high|high|")
    profile = si.probe_cluster(None, timeout_s=5)
    d = _directives(profile, account="other")
    assert "#SBATCH --account=other" in d and not any(x.startswith("#SBATCH --qos") for x in d)
    d = _directives(profile, account="other", qos="high")
    assert "#SBATCH --account=other" in d and "#SBATCH --qos=high" in d


# ---- chunked submission ---------------------------------------------------------------------------

def _args(**kw):
    base = dict(threads=2, slurm_job_name="printe_grid", slurm_outdir="slurm_logs",
                slurm_partition=None, slurm_account=None, slurm_qos=None, slurm_cpus=None,
                slurm_mem=None, slurm_time="24:00:00", slurm_pack="off",
                slurm_combos_per_node=None, slurm_max_concurrent=None,
                slurm_use_logical_cpus=False, slurm_no_probe=False, slurm_probe_timeout=5,
                printe_script="P.sh", ge=20, st=10, mut=7e-9, mxgs=1100, mngs=900,
                stop_margin=0.1, tstv=2.0, bed="b.bed", fasta="g.fa", te_lib=None,
                clean_lib="lib.fa", ratios="r.tsv")
    base.update(kw)
    return Namespace(**base)


def _write(tmp_path, n_tasks):
    sbatch = tmp_path / "slurm_grid" / "submit_array.sbatch"
    write_slurm_array_script(sbatch, _args(), tmp_path / "slurm_grid" / "combos_round_0.tsv",
                             n_tasks=n_tasks, runner_script=tmp_path / "runner.py")
    return sbatch.parent / "submit_chunks.sh"


def test_chunks_wait_for_each_other_when_max_submit_jobs_binds(tmp_path, monkeypatch, capsys):
    _stand_ins(tmp_path, monkeypatch, assoc="lab|normal|normal|3",
               config="MaxArraySize = 1001\nSelectType = select/cons_tres", max_submit=3)
    chunks = _write(tmp_path, n_tasks=7)
    out = capsys.readouterr().out
    assert "MaxSubmitJobs (3)" in out and "exceed MaxArraySize" not in out
    r = subprocess.run(["bash", str(chunks)], cwd=tmp_path, capture_output=True, text=True,
                       env={**os.environ, "POLL": "0"})
    assert r.returncode == 0, r.stdout + r.stderr
    calls = json.loads((tmp_path / "queue.json").read_text())["calls"]
    assert [c[:2] for c in calls] == [["0", "0-2"], ["3", "0-2"], ["6", "0-0"]]
    assert max(c[2] for c in calls) <= 3                # never more than 3 tasks queued


def test_chunks_go_in_at_once_when_only_max_array_size_binds(tmp_path, monkeypatch, capsys):
    _stand_ins(tmp_path, monkeypatch, assoc="lab|normal|normal|",
               config="MaxArraySize = 4\nSelectType = select/cons_tres")
    chunks = _write(tmp_path, n_tasks=7)
    assert "MaxArraySize (4)" in capsys.readouterr().out
    r = subprocess.run(["bash", str(chunks)], cwd=tmp_path, capture_output=True, text=True,
                       env={**os.environ, "POLL": "0"})
    assert r.returncode == 0, r.stdout + r.stderr
    calls = json.loads((tmp_path / "queue.json").read_text())["calls"]
    assert [c[:2] for c in calls] == [["0", "0-3"], ["4", "0-2"]]


def _calls(tmp_path):
    q = tmp_path / "queue.json"
    return json.loads(q.read_text())["calls"] if q.exists() else []


def test_a_round_that_needs_no_chunks_drops_the_last_rounds_submitter(tmp_path, monkeypatch):
    _stand_ins(tmp_path, monkeypatch, assoc="lab|normal|normal|3", config="MaxArraySize = 1001")
    chunks = _write(tmp_path, n_tasks=7)
    assert chunks.exists()
    _write(tmp_path, n_tasks=2)
    assert not chunks.exists()


def test_run_loop_submits_the_rounds_array_not_an_older_submitter(tmp_path, monkeypatch):
    from printe.grid import run_loop
    _stand_ins(tmp_path, monkeypatch)
    grid = tmp_path / "slurm_grid"
    grid.mkdir()
    (grid / "submit_chunks.sh").write_text("#!/bin/bash\necho stale > stale.txt\n")
    os.utime(grid / "submit_chunks.sh", (1000, 1000))   # left by an earlier round
    (grid / "submit_array.sbatch").write_text("#!/bin/bash\n#SBATCH --array=0-1%2\n")
    monkeypatch.setattr(run_loop, "wait_for_slurm_round", lambda *_args: None)
    run_loop.launch_round_slurm(tmp_path, "slurm_grid", "printe_grid", 0)
    assert not (tmp_path / "stale.txt").exists()
    assert [c[:2] for c in _calls(tmp_path)] == [["0", "0-1"]]


def test_an_older_submitter_is_ignored_even_with_the_same_timestamp_as_the_array(tmp_path, monkeypatch):
    """Coarse filesystem timestamps can give a leftover submit_chunks.sh and this round's
    submit_array.sbatch one and the same mtime; the array's own chunk count decides."""
    from printe.grid import run_loop
    _stand_ins(tmp_path, monkeypatch, assoc="lab|normal|normal|3", config="MaxArraySize = 1001")
    chunks = _write(tmp_path, n_tasks=2)                   # a round of one array
    sbatch = chunks.with_name("submit_array.sbatch")
    chunks.write_text("#!/bin/bash\necho stale > stale.txt\n")
    os.utime(chunks, (2000, 2000))
    os.utime(sbatch, (2000, 2000))
    monkeypatch.setattr(run_loop, "wait_for_slurm_round", lambda *_args: None)
    run_loop.launch_round_slurm(tmp_path, "slurm_grid", "printe_grid", 0)
    assert not (tmp_path / "stale.txt").exists()
    assert [c[:2] for c in _calls(tmp_path)] == [["0", "0-1"]]


@pytest.mark.parametrize("chunk_time, array_time", [(2000, 2000), (1000, 2000), (2000, 1000)],
                         ids=["same_timestamp", "submitter_older", "submitter_newer"])
def test_a_chunked_round_uses_its_submitter_whatever_the_timestamps(
        tmp_path, monkeypatch, chunk_time, array_time):
    from printe.grid import run_loop
    _stand_ins(tmp_path, monkeypatch, assoc="lab|normal|normal|3",
               config="MaxArraySize = 1001", max_submit=3)
    monkeypatch.setenv("POLL", "0")
    chunks = _write(tmp_path, n_tasks=7)                   # three chunks
    os.utime(chunks, (chunk_time, chunk_time))
    os.utime(chunks.with_name("submit_array.sbatch"), (array_time, array_time))
    monkeypatch.setattr(run_loop, "wait_for_slurm_round", lambda *_args: None)
    run_loop.launch_round_slurm(tmp_path, "slurm_grid", "printe_grid", 0)
    assert [c[:2] for c in _calls(tmp_path)] == [["0", "0-2"], ["3", "0-2"], ["6", "0-0"]]


def test_init_slurm_submit_submits_every_chunk(tmp_path, monkeypatch):
    _stand_ins(tmp_path, monkeypatch, assoc="lab|normal|normal|3",
               config="MaxArraySize = 1001", max_submit=3)
    for name in ("P.sh", "b.bed", "g.fa", "lib.fa", "r.tsv"):
        (tmp_path / name).write_text("")
    r = subprocess.run(
        [sys.executable, "-m", "printe.grid.guided_search", "init", "--samples", "7",
         "--seed", "7", "--scheduler", "slurm", "--slurm-pack", "off", "--slurm-submit",
         "--printe-script", "P.sh", "--ge", "20", "--st", "10", "--mut", "7e-9",
         "--mxgs", "1100", "--mngs", "900", "--tstv", "2", "--threads", "2",
         "--bed", "b.bed", "--fasta", "g.fa", "--clean-lib", "lib.fa", "--ratios", "r.tsv"],
        cwd=tmp_path, capture_output=True, text=True, env={**os.environ, "POLL": "0"})
    assert r.returncode == 0, r.stdout + r.stderr
    # the user is told which background process submits the chunks, and where it logs
    assert re.search(r"PID \d+", r.stdout) and "slurm_grid/submit_chunks.log" in r.stdout
    deadline = time.time() + 20                         # the submitter runs in the background
    while len(_calls(tmp_path)) < 3 and time.time() < deadline:
        time.sleep(0.2)
    assert [c[:2] for c in _calls(tmp_path)] == [["0", "0-2"], ["3", "0-2"], ["6", "0-0"]]
    assert max(c[2] for c in _calls(tmp_path)) <= 3


# ---- what each task asks for, and why --------------------------------------------------------------

def test_several_accounts_warn_only_when_no_account_is_given(tmp_path, monkeypatch):
    _stand_ins(tmp_path, monkeypatch, assoc="lab|normal|normal|\nother|high|high|")
    profile = si.probe_cluster(None, timeout_s=5)
    warned = [w for w in sb.plan_sbatch(profile, _request()).warnings_out if "2 accounts" in w]
    assert warned and "pass --slurm-account" in warned[0]
    plan = sb.plan_sbatch(profile, _request(account="lab"))
    assert "#SBATCH --account=lab" in plan.directives
    assert not any("accounts" in w for w in plan.warnings_out + plan.header_comments)


def test_a_cap_from_slurm_cpus_is_not_called_a_node_limit():
    node = si.ClusterProfile(slurm_available=True, node_cpus=128)
    plan = sb.plan_sbatch(node, _request(threads=250, cpus_per_task=48))
    assert plan.cpus_per_task == 48 and not any("clamp" in w for w in plan.warnings_out)
    assert "48 CPU(s) (--slurm-cpus)" in sb.describe_request(plan)
    plan = sb.plan_sbatch(node, _request(threads=250))
    assert plan.cpus_per_task == 128
    assert plan.warnings_out == ["cpus-per-task clamped from 250 (--threads) to 128, the CPUs "
                                 "of the partition's smallest node"]
    plan = sb.plan_sbatch(si.ClusterProfile(node_cpus=128, max_cpus_per_node=64),
                          _request(threads=250, cpus_per_task=100))
    assert plan.warnings_out[-1] == ("cpus-per-task clamped from 100 (--slurm-cpus) to 64, "
                                     "the partition's MaxCPUsPerNode")


@pytest.mark.parametrize("mxgs, margin, gib", [
    (6_080_574, 0.1, 2),            # a 6 Mb genome: 1 GB plus a little
    (215_863_286, 0.1, 2),          # Arabidopsis: 0.95 GB + 1 GB
    (2_500_000_000, 0.1, 12),       # 2.75 Gb * 4 = 10.2 GiB + 1 GiB
])
def test_run_memory_is_four_times_the_largest_genome_plus_1_gb(mxgs, margin, gib):
    args = Namespace(mxgs=mxgs, stop_margin=margin, fasta=None)
    assert sb.run_memory_gib(args) == gib


def test_run_memory_counts_a_starting_genome_larger_than_the_band(tmp_path):
    fasta = tmp_path / "g.fa"
    with open(fasta, "wb") as fh:          # 400 MiB on disk, sparse: a large starting genome
        fh.truncate(400 * 2**20)
    args = Namespace(mxgs=1000, stop_margin=0.1, fasta=str(fasta))
    assert sb.run_memory_gib(args) == 3     # 4 * 400 MiB = 1.56 GiB, + 1 GiB, rounded up
    assert sb.run_memory_gib(Namespace(mxgs=None, fasta=str(fasta))) is None


def test_memory_is_sized_from_the_genome_unless_slurm_mem_is_given():
    node = si.ClusterProfile(slurm_available=True, node_cpus=128, node_mem_mib=257400)
    plan = sb.plan_sbatch(node, _request(threads=64, run_mem_gib=2))
    assert "#SBATCH --mem=2G" in plan.directives          # not 64 CPUs' share, 118 GB
    said = sb.describe_request(plan)
    assert said.startswith("[SLURM] Each array task requests 64 CPU(s) (--threads), 2G memory "
                           "(sized from --mxgs: 4 x the largest genome a run may reach, plus "
                           "1 GB) and 24:00:00 walltime (--slurm-time); 7 task(s), at most 7 "
                           "at once.")
    assert "--slurm-cpus 4" in said                       # a run seldom uses 64 CPUs
    plan = sb.plan_sbatch(node, _request(threads=64, run_mem_gib=2, mem="8G", cpus_per_task=4))
    assert "#SBATCH --mem=8G" in plan.directives and "#SBATCH --cpus-per-task=4" in plan.directives
    assert "8G memory (--slurm-mem)" in sb.describe_request(plan)
    assert "--slurm-cpus 4 asks" not in sb.describe_request(plan)
    plan = sb.plan_sbatch(node, _request(threads=4))      # no size band known: the node's share
    assert "#SBATCH --mem=7400" in plan.directives
    assert "7400 MiB memory (the node's memory per CPU)" in sb.describe_request(plan)


def test_a_run_larger_than_the_node_is_named(tmp_path):
    node = si.ClusterProfile(slurm_available=True, node_cpus=8, node_mem_mib=16000)
    plan = sb.plan_sbatch(node, _request(run_mem_gib=40))
    assert any("may need 40G, more than the 16000 MiB" in w for w in plan.warnings_out)


def test_the_written_script_requests_the_genomes_memory_and_says_so(tmp_path, capsys):
    sbatch = tmp_path / "slurm_grid" / "submit_array.sbatch"
    write_slurm_array_script(sbatch, _args(slurm_no_probe=True, threads=64),
                             tmp_path / "combos.tsv", n_tasks=3, runner_script=tmp_path / "r.py")
    assert "#SBATCH --mem=2G" in sbatch.read_text()
    assert "[SLURM] Each array task requests 64 CPU(s) (--threads), 2G memory" in capsys.readouterr().out



def test_memory_is_sized_from_a_gzipped_genomes_uncompressed_length(tmp_path, monkeypatch):
    # A gzipped FASTA is far smaller on disk than the genome it holds: size from its content.
    import gzip
    fa = tmp_path / "start.fa.gz"
    with gzip.open(fa, "wb") as out:
        out.write(b">chr1\n")
        for _ in range(30):
            out.write(b"A" * 1_000_000)
    assert fa.stat().st_size < 1_000_000
    assert sb.genome_bytes(fa) >= 30_000_000
    monkeypatch.setattr(sb, "genome_bytes", lambda path: 3_000_000_000)
    assert sb.run_memory_gib(Namespace(mxgs=1, stop_margin=0.0, fasta=str(fa))) == 13
