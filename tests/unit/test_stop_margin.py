"""The early-stop band is the hit band widened by --stop-margin; hits stay narrow."""

import json
import subprocess
import sys
from argparse import Namespace

from printe.grid.grid_utils import build_printe_cmd, write_local_array_script
from printe.grid.guided_search import create_search_state, harvest_results, parse_run_one_args


def _args(**kw):
    base = dict(
        threads=4, slurm_outdir="slurm_logs", clean_lib="lib_clean.fa", te_lib=None,
        printe_script="/opt/printe/PrinTE.sh", ge=20, st=10, mut=7e-9, tstv=2.0,
        mxgs=1000, mngs=900, bed="b.bed", fasta="g.fa", ratios="r.tsv",
        stop_margin=0.1)
    base.update(kw)
    return Namespace(**base)


def _flag(cmd, name):
    return cmd[cmd.index(name) + 1]


def _cmd(tmp_path, **kw):
    return build_printe_cmd(("1e-12", "1e-11", 50, 4), _args(**kw), tmp_path, tmp_path)


def test_cmd_widens_stop_band(tmp_path):
    cmd = _cmd(tmp_path)
    assert _flag(cmd, "-mxgs") == "1100"
    assert _flag(cmd, "-mngs") == "810"


def test_cmd_zero_margin_keeps_band(tmp_path):
    cmd = _cmd(tmp_path, stop_margin=0)
    assert (_flag(cmd, "-mxgs"), _flag(cmd, "-mngs")) == ("1000", "900")


def test_launcher_passes_margin(tmp_path):
    sh = tmp_path / "submit_array.sh"
    write_local_array_script(sh, _args(), tmp_path / "combos.tsv", 2, tmp_path / "r.py", 2)
    assert '--stop-margin "0.1"' in sh.read_text()


def test_sbatch_launcher_passes_margin(tmp_path):
    from printe.grid import slurm_sbatch as sb
    assert '--stop-margin "0.1"' in sb._runner_passthrough(_args())


def test_run_one_parser_reads_margin(monkeypatch):
    monkeypatch.setattr(sys, "argv", [
        "x", "--run-one", "--combo-file", "c.tsv", "--combo-index", "0",
        "--printe-script", "P.sh", "--ge", "20", "--st", "10", "--mut", "7e-9",
        "--mxgs", "1000", "--mngs", "900", "--tstv", "2", "--threads", "1",
        "--bed", "b", "--fasta", "f", "--clean-lib", "l", "--ratios", "r",
        "--stop-margin", "0.1"])
    assert parse_run_one_args().stop_margin == 0.1


def test_state_stores_margin_and_next_round_launcher_uses_it(tmp_path, monkeypatch):
    from printe.grid import guided_search as gs
    monkeypatch.chdir(tmp_path)
    pa = {k: v for k, v in vars(_args()).items()}
    create_search_state("search_state.json", ge=20, mngs=900, mxgs=1000, alpha=0.5,
                        printe_args=pa, slurm_args={"scheduler": "local"},
                        stop_margin=0.1)
    state = json.loads((tmp_path / "search_state.json").read_text())
    assert state["stop_margin"] == 0.1
    assert state["mxgs"] == 1000 and state["mngs"] == 900
    # the namespace `next` builds for the launcher carries the margin
    ns = gs._launch_namespace(gs.load_search_state("search_state.json"))
    assert ns.stop_margin == 0.1
    sh = tmp_path / "submit_array.sh"
    write_local_array_script(sh, ns, tmp_path / "combos.tsv", 2, tmp_path / "r.py", 2)
    assert '--stop-margin "0.1"' in sh.read_text()


def test_init_help_documents_margin():
    out = subprocess.run([sys.executable, "-m", "printe.grid.guided_search", "init", "--help"],
                         capture_output=True, text=True).stdout
    assert "--stop-margin" in out


def _fasta(path, n):
    path.write_text(">c\n" + "A" * n + "\n")


def _finished(d):
    (d / "pipeline.log").write_text("Pipeline started at Tue\nPipeline completed at Tue\n")


def test_harvest_band_unchanged_by_margin(tmp_path):
    for name, n in [
        ("insertion_rates_1e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 1000),
        ("insertion_rates_2e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 1150),
    ]:
        d = tmp_path / name
        d.mkdir()
        _fasta(d / "gen100_final.fasta", n)
        _finished(d)
    rows = harvest_results(tmp_path, ge=100, mngs=900, mxgs=1100, current_round=0)
    by_size = {r["genome_size"]: r["direction"] for r in rows}
    assert by_size == {1000: "hit", 1150: "too_large"}


def test_stop_margin_must_be_from_0_to_below_1(monkeypatch, capsys):
    import pytest
    base = ["x", "--run-one", "--combo-file", "c.tsv", "--combo-index", "0",
            "--printe-script", "P.sh", "--ge", "20", "--st", "10", "--mut", "7e-9",
            "--mxgs", "1000", "--mngs", "900", "--tstv", "2", "--threads", "1",
            "--bed", "b", "--fasta", "f", "--clean-lib", "l", "--ratios", "r", "--stop-margin"]
    for ok in ("0", "0.5", "0.99"):
        monkeypatch.setattr(sys, "argv", base + [ok])
        assert parse_run_one_args().stop_margin == float(ok)
    for bad in ("1", "1.5", "-0.1", "nan"):
        monkeypatch.setattr(sys, "argv", base + [bad])
        with pytest.raises(SystemExit) as e:
            parse_run_one_args()
        assert e.value.code == 2
        assert "--stop-margin" in capsys.readouterr().err
    out = subprocess.run([sys.executable, "-m", "printe.grid.guided_search", "init",
                          "--stop-margin", "1"], capture_output=True, text=True)
    assert out.returncode == 2 and "--stop-margin" in out.stderr


def _run(name, n, tmp_path):
    d = tmp_path / name
    d.mkdir()
    _fasta(d / "gen100_final.fasta", n)
    _finished(d)
    return d / "gen100_final.fasta"


def _harvest(tmp_path):
    from printe.grid import guided_search as gs
    gs.cmd_harvest(Namespace(run_dir=".", ge=None, mngs=None, mxgs=None))
    rows = gs.read_training_data(tmp_path / "training_data.tsv")
    return {r["ins"]: (r["genome_size"], r["direction"]) for r in rows}


def test_harvest_reuses_sizes_of_unchanged_finished_runs(tmp_path, monkeypatch):
    import os

    from printe.grid import guided_search as gs
    monkeypatch.chdir(tmp_path)
    (tmp_path / "search_state.json").write_text(
        json.dumps({"round": 1, "ge": 100, "mngs": 900, "mxgs": 1100}))
    a = _run("insertion_rates_1e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 1000, tmp_path)
    _run("insertion_rates_2e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 1150, tmp_path)
    for f in tmp_path.glob("insertion_rates_*/*"):
        os.utime(f, (1000, 1000))                  # finished long before any harvest
    assert _harvest(tmp_path) == {"1e-9": (1000, "hit"), "2e-9": (1150, "too_large")}

    measured = []
    real = gs.genome_bp
    monkeypatch.setattr(gs, "genome_bp", lambda p: measured.append(p.parent.name) or real(p))
    assert _harvest(tmp_path) == {"1e-9": (1000, "hit"), "2e-9": (1150, "too_large")}
    assert measured == []                          # both sizes came from the last harvest

    _fasta(a, 1050)                                # a run redone since: measured again
    later = os.path.getmtime(tmp_path / "training_data.tsv") + 10
    os.utime(a, (later, later))
    assert _harvest(tmp_path)["1e-9"] == (1050, "hit")
    assert measured == [a.parent.name]


def test_harvest_measures_again_a_size_saved_as_file_bytes(tmp_path, monkeypatch):
    """A training table from before sizes were bp holds each finished run's file size,
    which a bp count can never equal (the file also holds a header and newlines)."""
    import os

    monkeypatch.chdir(tmp_path)
    (tmp_path / "search_state.json").write_text(
        json.dumps({"round": 1, "ge": 100, "mngs": 900, "mxgs": 1100}))
    fa = _run("insertion_rates_1e-9_deletion_rates_1e-9_solo_ratio_50_length_bias_1", 1000, tmp_path)
    os.utime(fa, (1000, 1000))
    nbytes = fa.stat().st_size
    (tmp_path / "training_data.tsv").write_text(
        "round\tins\tdel\tsr\tk\tgenome_size\tsource\tdirection\tr2\tpi_lo\tpi_hi\tweight\n"
        f"0\t1e-9\t1e-9\t50\t1\t{nbytes}\tcompleted\thit\t\t\t\t1.0\n")
    assert _harvest(tmp_path) == {"1e-9": (1000, "hit")}
