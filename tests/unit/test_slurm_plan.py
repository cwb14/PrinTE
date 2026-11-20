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
