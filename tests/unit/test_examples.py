"""The Arabidopsis tutorial (examples/arabidopsis): its scripts parse, hold no
machine-specific paths, carry the tutorial's settings, its plots render, and its
page (README.md) shows each step in one layout with the scripts' real commands."""
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
EX = ROOT / "examples" / "arabidopsis"

# The tutorial runs on Linux only (README: What you need), so the tests that run its
# scripts do too; macOS has an older bash and other tools.
linux_only = pytest.mark.skipif(sys.platform != "linux",
                                reason="the tutorial's scripts run on Linux only")

# The tutorial's settings, as `config.sh` must define them.
GLOBAL = {
    "SPECIES": "Atha Aare Ahal Alyr Chis",
    "ANCESTOR": "Chis Atha",
    "TARGET": "Chis",
    "GEN_TIME": "1",
    "MUT_RATE": "7e-9",
    "TSTV": "2.0",
    "CDS_PERCENT": "20",
    "FRAG_PERCENT": "30",
    "FILLER": "MITE/DTA",
    "SIZE_TOL": "0.02",
    "N_RUNS": "10",
    "N_REANNOTATE": "2",
    "THREADS": "16",
    "SEED": "7",
    "ST": "445000",
    "FULL": "0",
    "FULL_INS": "1e-9 1e-17",
    "FULL_DEL": "1e-9 1e-17",
    "FULL_SR": "5 95 5",
    "FULL_K": "0 10 1",
    "ALPHAS": "0 0 10 1",
}
DEMO_FIELDS = {"DEMO_INS": 2, "DEMO_DEL": 2, "DEMO_SR": 3, "DEMO_K": 3}


def _source_config(extra_env=None):
    """Source config.sh in a clean bash and return the variables it sets."""
    names = list(GLOBAL) + list(DEMO_FIELDS)
    script = f'set -euo pipefail\nsource "{EX / "config.sh"}"\n' + "\n".join(
        f'echo "{n}=${{{n}[*]}}"' for n in names)
    env = {"PATH": os.environ["PATH"], "HOME": os.environ.get("HOME", "/tmp")}
    env.update(extra_env or {})
    r = subprocess.run(["bash", "-c", script], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr
    return dict(line.split("=", 1) for line in r.stdout.splitlines())


def _text_files():
    for p in sorted(EX.rglob("*")):
        rel = p.relative_to(EX)
        if not p.is_file() or rel.parts[0] == "work" or ".sif" in p.name:
            continue
        try:
            yield rel, p.read_text()
        except UnicodeDecodeError:
            continue  # images, archives


def _ltr_table(path, pdists):
    """A tiny LTRquest-like table: '#' header, age in the column named p_dist."""
    rows = ["#seq_id\tseq_len\tstatus\tltr5_start\tp_dist\tfamily"]
    for i, p in enumerate(pdists):
        rows.append(f"chr1:{1000 * i + 1}-{1000 * i + 600}#LTR/Gypsy/Tat\t600\tpass\t1\t{p}\tf{i}")
    path.write_text("\n".join(rows) + "\n")


def _plots(*args):
    return subprocess.run([sys.executable, str(EX / "plots.py"), *map(str, args)],
                          capture_output=True, text=True)


def _is_png(path):
    return path.is_file() and path.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_step_scripts_parse():
    steps = sorted((EX / "steps").glob("*.sh"))
    assert [p.name[:2] for p in steps] == [f"{i:02d}" for i in range(11)]
    for p in steps + [EX / "run_all.sh", EX / "config.sh"]:
        r = subprocess.run(["bash", "-n", str(p)], capture_output=True, text=True)
        assert r.returncode == 0, f"{p.name}: {r.stderr}"


def test_no_server_specific_paths():
    files = list(_text_files())
    assert files, "examples/arabidopsis is empty"
    bad = [f"{rel}: {word}" for rel, text in files
           for word in ("/data2", "/home/", "chris", "mambaforge") if word in text]
    assert not bad, bad


@linux_only
def test_config_values():
    got = _source_config()
    assert {k: got[k] for k in GLOBAL} == GLOBAL
    for name, n in DEMO_FIELDS.items():
        assert len(got[name].split()) == n, f"{name}={got[name]!r}"
    over = _source_config({"THREADS": "32", "SPECIES": "Aaa Bbb", "FULL": "1"})
    assert (over["THREADS"], over["SPECIES"], over["FULL"]) == ("32", "Aaa Bbb", "1")


def test_pins_are_exact():
    text = (EX / "config.sh").read_text()
    assert "ghcr.io/cwb14/ltrquest:sha-5042a1e" in text
    assert "ghcr.io/cwb14/printe:1.0.4" in text
    assert ":latest" not in text


def test_accessions_and_tree_match_species():
    lines = (EX / "data" / "accessions.tsv").read_text().splitlines()
    assert lines[0] == "species\taccession\tsequence_md5"
    rows = [line.split("\t") for line in lines[1:]]
    assert len(rows) == 9
    assert all(len(r) == 3 and re.fullmatch(r"[0-9a-f]{32}", r[2]) for r in rows)
    species = GLOBAL["SPECIES"].split()
    assert {r[0] for r in rows} == set(species)
    tree = (EX / "data" / "arab_At4.time.nwk").read_text()
    assert set(re.findall(r"[(,]([A-Za-z]\w*):", tree)) == set(species)


def test_plots_smoke(tmp_path):
    a, b = tmp_path / "Aaa_depth0_clean_ltr.tsv", tmp_path / "Bbb_depth0_clean_ltr.tsv"
    _ltr_table(a, [0.0, 0.004, 0.012, 0.05])
    _ltr_table(b, [0.002, 0.03])
    out = tmp_path / "ages.png"
    r = _plots("ages", "--ltr-tables", a, b, "-o", out)
    assert r.returncode == 0, r.stderr
    assert _is_png(out) and out.stat().st_size > 1000
    assert not list(tmp_path.glob("*.tmp*")), "temporary file left behind"


def test_plots_refuses_headerless_table(tmp_path):
    t = tmp_path / "Aaa_depth0_clean_ltr.tsv"
    t.write_text("chr1:1-600\t600\tpass\t5430\t7337\t0.01\n")
    out = tmp_path / "ages.png"
    r = _plots("ages", "--ltr-tables", t, "-o", out)
    assert r.returncode == 1
    assert "header" in r.stderr and "Traceback" not in r.stderr
    assert not out.exists()


COMPOSITE_HEADER = (
    "insertion_rate\tdeletion_rate\tsolo_ratio\tlength_bias\tref_ltr_rt_count\t"
    "exp_ltr_rt_count\tref_cumulative_length\texp_cumulative_length\tref_genome_size\t"
    "exp_genome_size\traw_distribution_distance\td_sample_count\td_cumulative_length\t"
    "d_genome_size\td_distribution\talpha_sample_count\talpha_cumulative_length\t"
    "alpha_genome_size\talpha_distribution\tComposite")


def _composite(path, rows):
    """rows: (ins, del, sr, k, exp_genome_size, composite); 0 size = imputed row."""
    out = [COMPOSITE_HEADER]
    for ins, dl, sr, k, size, comp in rows:
        out.append("\t".join(map(str, [ins, dl, sr, k, 6, 5, 3600, 3000, 77000000, size,
                                       0.01, 0.1, 0.1, 0.01, 0.02, 0, 0, 1, 10, comp])))
    path.write_text("\n".join(out) + "\n")


def test_plots_fit_smoke(tmp_path):
    full, yours = tmp_path / "composite_full.tsv", tmp_path / "composite_yours.tsv"
    _composite(full, [("1e-11", "2e-12", 40, 3, 76900000, 0.31),
                      ("3e-11", "1e-11", 55, 5, 77200000, 0.12),
                      ("8e-12", "5e-13", 70, 0, 77500000, 0.45)])
    _composite(yours, [("2e-11", "4e-12", 35, 2, 77100000, 0.2),
                       ("5e-10", "1e-15", 90, 9, 0, 0.55)])
    ref, best = tmp_path / "Chis_depth0_clean_ltr.tsv", tmp_path / "best.tsv"
    _ltr_table(ref, [0.0, 0.01, 0.02, 0.04, 0.08])
    _ltr_table(best, [0.0, 0.012, 0.03])
    out = tmp_path / "fit.png"
    r = _plots("fit", "--composite", full, "--yours", yours, "--ref-tsv", ref,
               "--best-tsv", best, "-o", out)
    assert r.returncode == 0, r.stderr
    assert _is_png(out)


def _example_copy(tmp_path):
    ex = tmp_path / "arabidopsis"
    shutil.copytree(EX, ex, ignore=shutil.ignore_patterns("work", "*.sif", "full_results"))
    (ex / "work" / "genomes").mkdir(parents=True)
    return ex


def _run_step(ex, script):
    # No apptainer on this PATH: a step that tries to run a tool fails at once.
    env = {"PATH": "/usr/bin:/bin", "HOME": os.environ.get("HOME", "/tmp")}
    return subprocess.run(["bash", str(ex / "steps" / script)], capture_output=True,
                          text=True, env=env)


@linux_only
def test_step_skips_when_its_output_exists(tmp_path):
    ex = _example_copy(tmp_path)
    (ex / "work" / "genomes" / "tree.nwk").write_text("(A:1,B:1);\n")
    r = _run_step(ex, "02_check_tree.sh")
    assert r.returncode == 0, r.stdout + r.stderr
    assert "== step 02: already done" in r.stdout
    assert "== step 02: check the dated tree" in (ex / "work" / "logs" / "02.log").read_text()


@linux_only
def test_step_does_not_trust_a_temporary_output(tmp_path):
    ex = _example_copy(tmp_path)
    (ex / "work" / "genomes" / "tree.nwk.tmp").write_text("(A:1,B:1);\n")
    r = _run_step(ex, "02_check_tree.sh")
    assert r.returncode != 0
    assert "already done" not in r.stdout
    assert not (ex / "work" / "genomes" / "tree.nwk").exists()


@linux_only
def test_run_all_rejects_unknown_option():
    r = subprocess.run(["bash", str(EX / "run_all.sh"), "--frm", "03"],
                       capture_output=True, text=True)
    assert r.returncode != 0
    assert "--from" in r.stderr


def _bash_config(lines, extra_env=None):
    env = {"PATH": os.environ["PATH"], "HOME": os.environ.get("HOME", "/tmp")}
    env.update(extra_env or {})
    script = f'set -euo pipefail\nsource "{EX / "config.sh"}"\n' + "\n".join(lines)
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True, env=env)


@linux_only
def test_fit_snapshots_arithmetic():
    # n = max(1, round(GE / ST)); ST = round(GE / n); GE = n x ST. Prints "n ST GE".
    cases = {
        (8900000, 445000): "20 445000 8900000",       # Arabidopsis: unchanged
        (2254267, 445000): "5 450853 2254265",        # Ahal-Alyr to Alyr
        (100000, 445000): "1 100000 100000",          # branch shorter than one step
        (1112500, 445000): "3 370833 1112499",        # 2.5 rounds up
        (4300000000, 215000000): "20 215000000 4300000000",  # beyond 32-bit integers
    }
    r = _bash_config([f"fit_snapshots {ge} {st}" for ge, st in cases])
    assert r.returncode == 0, r.stderr
    assert r.stdout.splitlines() == list(cases.values())


@linux_only
def test_config_rejects_spaces_in_paths():
    for var in ("BINDS", "PRINTE_SIF", "LTRQUEST_SIF"):
        r = _bash_config(["echo sourced"], {var: "/tmp/with space/x"})
        assert r.returncode == 1 and "space" in r.stderr, (var, r.stdout, r.stderr)


def _plots_module():
    import importlib.util
    spec = importlib.util.spec_from_file_location("tutorial_plots", EX / "plots.py")
    mod = importlib.util.module_from_spec(spec)
    keep, sys.dont_write_bytecode = sys.dont_write_bytecode, True  # no __pycache__ in examples/
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.dont_write_bytecode = keep
    return mod


def test_plots_colors_and_narrow_log_ticks():
    p = _plots_module()
    assert p.YOURS_COLOR != p.BEST_COLOR
    for lo, hi in ((8e-12, 2e-11), (3e-12, 1e-10), (1e-17, 1e-9)):
        fig, ax = p.plt.subplots()
        ax.set_xscale("log")
        ax.set_xlim(lo, hi)
        p.log_ticks(ax.xaxis, lo, hi)
        fig.canvas.draw()
        a, b = ax.get_xlim()
        ticks = [v for v in ax.xaxis.get_major_locator()() if a <= v <= b]
        labels = [ax.xaxis.get_major_formatter()(v, i) for i, v in enumerate(ticks)]
        assert len(ticks) >= 3 and all(labels), (lo, hi, ticks, labels)
        p.plt.close(fig)


# ---- step scripts run with a stand-in apptainer: "apptainer exec [-B D] IMAGE CMD" runs
# CMD from this test environment (python, printe-score and printe-track1 are installed here)

FAKE_APPTAINER = """#!/usr/bin/env bash
[[ $1 == exec ]] || { echo "fake apptainer: exec only" >&2; exit 1; }
shift
while [[ $1 == -* ]]; do case $1 in -B|--bind) shift 2 ;; *) shift ;; esac; done
shift
exec "$@"
"""
GE = 1000
RUN = "insertion_rates_{}_deletion_rates_{}_solo_ratio_{}_length_bias_{}"


def _fake_env(tmp_path, **extra):
    bindir = tmp_path / "fakebin"
    bindir.mkdir(exist_ok=True)
    (bindir / "apptainer").write_text(FAKE_APPTAINER)
    (bindir / "apptainer").chmod(0o755)
    env = {"PATH": f"{bindir}:{Path(sys.executable).parent}:/usr/bin:/bin",
           "HOME": os.environ.get("HOME", "/tmp"), "THREADS": "2"}
    env.update(extra)
    return env


def _scoring_inputs(ex, runs):
    """Chis genome index and LTR table, and work/search as step 8 and 9 leave it.
    runs: (ins, del, sr, k, pdists or None); None = not re-annotated."""
    w = ex / "work"
    (w / "genomes" / "Chis.fa.fai").write_text("chr1\t60000\t6\t60\t61\nchr2\t40000\t61007\t60\t61\n")
    (w / "ltr").mkdir()
    _ltr_table(w / "ltr" / "Chis_depth0_clean_ltr.tsv", [0.0, 0.004, 0.01, 0.02, 0.05])
    s = w / "search"
    s.mkdir()
    (s / "search_state.json").write_text(json.dumps({"round": 1, "ge": GE, "st": 100}))
    (s / "harvest.txt").write_text("Harvested\n")
    rows = ["round\tins\tdel\tsr\tk\tgenome_size\tsource\tdirection\tr2\tpi_lo\tpi_hi\tweight"]
    for ins, dl, sr, k, pdists in runs:
        d = s / RUN.format(ins, dl, sr, k)
        d.mkdir()
        rows.append(f"0\t{ins}\t{dl}\t{sr}\t{k}\t100000\tcompleted\thit\t\t\t\t1.0")
        if pdists is not None:
            (d / f"gen{GE}_final.fasta.fai").write_text("chr1\t61000\t6\t60\t61\nchr2\t39500\t62024\t60\t61\n")
            _ltr_table(d / f"gen{GE}_LTR_depth0_clean_ltr.tsv", pdists)
    (s / "training_data.tsv").write_text("\n".join(rows) + "\n")


def _bundle(ex, tmp_path, manifest, runs):
    src = tmp_path / "bundle"
    src.mkdir()
    if manifest is not None:
        (src / "manifest.tsv").write_text("target\tancestor\tge\n" + "\t".join(manifest) + "\n")
    for ins, dl, sr, k, pdists in runs:
        d = src / RUN.format(ins, dl, sr, k)
        d.mkdir()
        (d / f"gen{GE}_final.fasta.fai").write_text("chr1\t60500\t6\t60\t61\nchr2\t39900\t61520\t60\t61\n")
        _ltr_table(d / f"gen{GE}_LTR_depth0_clean_ltr.tsv", pdists)
    (ex / "full_results").mkdir()
    subprocess.run(["tar", "-czf", str(ex / "full_results" / "full_results.tar.gz"), "-C", str(src), "."],
                   check=True)


THREE_RUNS = [("1e-11", "2e-12", 40, 3, [0.0, 0.006, 0.012, 0.03]),
              ("3e-11", "1e-12", 60, 7, [0.001, 0.02, 0.04]),
              ("2e-11", "5e-12", 80, 1, [0.0, 0.004, 0.01, 0.02, 0.05])]


@linux_only
def test_step9_reads_generations_from_step8_and_handles_no_finished_run(tmp_path):
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, [])
    (ex / "work" / "search" / "training_data.tsv").write_text(
        "round\tins\tdel\tsr\tk\tgenome_size\tsource\tdirection\tr2\tpi_lo\tpi_hi\tweight\n"
        "0\t1e-11\t1e-12\t50\t5\t150000\tprojected\ttoo_large\t0.9\t1\t2\t0.9\n")
    r = subprocess.run(["bash", str(ex / "steps" / "09_reannotate.sh")], capture_output=True,
                       text=True, env=_fake_env(tmp_path))
    assert r.returncode == 0, r.stdout + r.stderr
    assert "0 finished runs to re-annotate" in r.stdout


def test_step10_scores_with_the_alphas_setting():
    text = (EX / "steps" / "10_score.sh").read_text()
    assert text.count("--alphas $ALPHAS") == 2
    assert "--alphas 0 0 10 1" not in text


@linux_only
def test_step10_refuses_full_results_made_for_another_target(tmp_path):
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, THREE_RUNS)
    _bundle(ex, tmp_path, ("Ahal", "Ahal,Alyr", str(GE)), THREE_RUNS)
    r = subprocess.run(["bash", str(ex / "steps" / "10_score.sh")], capture_output=True,
                       text=True, env=_fake_env(tmp_path))
    out = r.stdout + r.stderr
    assert r.returncode == 1, out
    assert "made for" in out and "FULL=1" in out
    assert not (ex / "work" / "score").exists()


@linux_only
def test_step10_stops_when_full_results_cannot_be_downloaded(tmp_path):
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, THREE_RUNS)
    (ex / "full_results").mkdir()
    (ex / "full_results" / "full_results.sha256").write_text("0" * 64 + "  full_results.tar.gz\n")
    r = subprocess.run(["bash", str(ex / "steps" / "10_score.sh")], capture_output=True, text=True,
                       env=_fake_env(tmp_path, BUNDLE_URL=f"file://{tmp_path}/no_such_file.tar.gz"))
    out = r.stdout + r.stderr
    assert r.returncode == 1, out
    assert "could not download our full results" in out and "FULL=1" in out
    assert not (ex / "work" / "score").exists()
    assert not list((ex / "work").glob("full_results.tar.gz*"))


@linux_only
def test_step10_stops_when_the_bundle_fails_its_checksum(tmp_path):
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, THREE_RUNS)
    _bundle(ex, tmp_path, ("Chis", "Chis,Atha", str(GE)), THREE_RUNS)
    (ex / "full_results" / "full_results.sha256").write_text("0" * 64 + "  full_results.tar.gz\n")
    r = subprocess.run(["bash", str(ex / "steps" / "10_score.sh")], capture_output=True, text=True,
                       env=_fake_env(tmp_path))
    out = r.stdout + r.stderr
    assert r.returncode == 1, out
    assert "checksum" in out and not (ex / "work" / "score").exists()


@linux_only
def test_step10_scores_your_own_search_with_full1(tmp_path):
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, THREE_RUNS + [("5e-11", "1e-13", 20, 5, None)])
    r = subprocess.run(["bash", str(ex / "steps" / "10_score.sh")], capture_output=True,
                       text=True, env=_fake_env(tmp_path, FULL="1"))
    out = r.stdout + r.stderr
    assert r.returncode == 0, out
    assert "your own search" in out
    score = ex / "work" / "score"
    rows = (score / "composite_full.tsv").read_text().splitlines()
    assert len(rows) == 5                     # header + 3 scored + 1 not re-annotated
    assert len((score / "composite_yours.tsv").read_text().splitlines()) == 1
    assert _is_png(score / "fit.png") and (score / "contour_full.pdf").stat().st_size > 0


@linux_only
def test_step10_scores_matching_full_results_and_your_runs(tmp_path):
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, THREE_RUNS[:1] + [("5e-11", "1e-13", 20, 5, None)])
    _bundle(ex, tmp_path, ("Chis", "Chis,Atha", str(GE)), THREE_RUNS)
    r = subprocess.run(["bash", str(ex / "steps" / "10_score.sh")], capture_output=True,
                       text=True, env=_fake_env(tmp_path))
    out = r.stdout + r.stderr
    assert r.returncode == 0, out
    score = ex / "work" / "score"
    assert len((score / "composite_full.tsv").read_text().splitlines()) == 4
    yours = (score / "composite_yours.tsv").read_text().splitlines()
    assert len(yours) == 3                     # header + 1 scored + 1 not re-annotated
    assert "Your runs" in out and _is_png(score / "fit.png")


def _step8_inputs(ex):
    g = ex / "work" / "genomes"
    (g / "tree.nwk").write_text("((Chis:8.9,Atha:8.9):1.5,Aare:10.4);\n")
    (g / "Chis.fa.fai").write_text("chr1\t77065948\t6\t60\t61\n")
    s = ex / "work" / "search"
    s.mkdir()
    (s / "search_state.json").write_text(json.dumps({"round": 1, "ge": 8900000}))
    return s


@linux_only
@pytest.mark.parametrize("recorded", [None, "FULL=0 an earlier setting"])
def test_step8_stops_when_work_search_holds_another_search(tmp_path, recorded):
    """A search already in work/search is resumed only with the settings it started
    with; otherwise step 8 stops before running anything and says how to start over."""
    ex = _example_copy(tmp_path)
    s = _step8_inputs(ex)
    if recorded is not None:
        (s / "settings.txt").write_text(recorded + "\n")
    r = subprocess.run(["bash", str(ex / "steps" / "08_evolve.sh")], capture_output=True,
                       text=True, env=_fake_env(tmp_path, FULL="1"))
    out = r.stdout + r.stderr
    assert r.returncode == 1, out
    assert "delete work/search" in out and "FULL=1" in out
    assert sorted(p.name for p in s.iterdir()) == sorted(
        ["search_state.json"] + ([] if recorded is None else ["settings.txt"]))


def test_step8_first_round_has_at_least_30_runs_with_full1():
    """printe-grid next learns from at least 30 runs, so FULL=1 starts with 30 or more."""
    text = (EX / "steps" / "08_evolve.sh").read_text()
    assert "N_INIT=$N_RUNS\nif [[ $FULL == 1 ]] && (( N_RUNS < 30 )); then N_INIT=30; fi" in text, \
        "08_evolve.sh: with FULL=1, round 0 needs max(N_RUNS, 30) runs"
    assert "init --samples $N_INIT" in text
    assert "run_loop --target-hits 200 --max-rounds 500 --samples $N_RUNS" in text


@linux_only
def test_step10_says_to_run_step9_when_no_run_was_annotated(tmp_path):
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, [(ins, dl, sr, k, None) for ins, dl, sr, k, _ in THREE_RUNS])
    r = subprocess.run(["bash", str(ex / "steps" / "10_score.sh")], capture_output=True,
                       text=True, env=_fake_env(tmp_path, FULL="1"))
    out = r.stdout + r.stderr
    assert r.returncode == 1, out
    assert "step 9" in out and "Traceback" not in out
    assert not (ex / "work" / "score").exists()


def test_step5_weights_come_from_the_species_in_the_library():
    """The ratios pool the LTR tables of SPECIES, the same species the library is
    built from, not every table that happens to be in work/ltr."""
    text = (EX / "steps" / "05_library.sh").read_text()
    assert "../ltr/*_depth0_clean_ltr.tsv" not in text
    assert 'for tip in "${SPECIES[@]}"; do TABLES+=(../ltr/${tip}_depth0_clean_ltr.tsv); done' in text
    assert '--ltr-tables "${TABLES[@]}"' in text


def test_all_runs_carries_each_runs_round():
    """full_results/all_runs.tsv gives the round that ran each run: its runs and runs on
    target per round are those of expected/search_summary.tsv, and round 0 is
    the settings of round0_combos.tsv's size."""
    import csv
    with open(EX / "full_results" / "all_runs.tsv", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with open(EX / "expected" / "search_summary.tsv", newline="") as f:
        summary = list(csv.DictReader(f, delimiter="\t"))
    got = [(r["round"], sum(row["round"] == r["round"] for row in rows),
            sum(row["round"] == r["round"] and row["direction"] == "hit" for row in rows))
           for r in summary]
    assert got == [(r["round"], int(r["runs"]), int(r["hits"])) for r in summary]
    assert len(rows) == sum(int(r["runs"]) for r in summary)


# ---- the tutorial page: one '## Step N' section per script, each in the same five parts,
# showing the scripts' real commands and images that exist

README = EX / "README.md"
STEP_LABELS = ("What it does", "Run", "You'll see", "What it means", "For your species")
TOOL_PREFIXES = ("$PRINTE", "$LTRQUEST", "$KMER2LTR", "apptainer", "printe", "curl")
# The interpretation after Step 10 has the step layout without **Run** (no script of its own)
FIT_SECTION = "What the fit tells you"
FIT_LABELS = ("What it does", "You'll see", "What it means", "For your species")


def _readme_sections():
    """[(heading, section text)] for every '## ' heading (headings inside code blocks ignored)."""
    sections, fence = [], False
    for line in README.read_text().splitlines():
        if line.startswith("```"):
            fence = not fence
        if not fence and line.startswith("## "):
            sections.append((line[3:], []))
        elif sections:
            sections[-1][1].append(line)
    return [(heading, "\n".join(body)) for heading, body in sections]


def _readme_steps():
    """{N: section text} for every '## Step N' heading."""
    steps = {}
    for heading, body in _readme_sections():
        m = re.match(r"Step (\d+)\b", heading)
        if m:
            assert int(m.group(1)) not in steps, f"two sections for Step {m.group(1)}"
            steps[int(m.group(1))] = body
    return steps


def _bash_blocks(text):
    return re.findall(r"(?ms)^```bash\n(.*?)^```", text)


def _join_continued(text):
    """Join backslash-continued lines (indentation dropped), so a command spread over
    several lines compares as one."""
    return re.sub(r"\\\n[ \t]*", "", text)


def test_readme_steps_have_five_parts():
    steps = _readme_steps()
    scripts = {int(p.name[:2]): p.name for p in (EX / "steps").glob("[0-9][0-9]_*.sh")}
    assert sorted(steps) == sorted(scripts), "the page needs one '## Step N' section per steps/NN_*.sh"
    for n, body in steps.items():
        at = [body.find(f"**{label}**") for label in STEP_LABELS]
        missing = [label for label, i in zip(STEP_LABELS, at) if i < 0]
        assert not missing, f"Step {n} lacks {missing}"
        assert at == sorted(at), f"Step {n}: the parts are not in the order {STEP_LABELS}"
        run = _bash_blocks(body[at[1]:at[2]])
        assert run, f"Step {n}: no ```bash block under **Run**"
        assert any(f"bash steps/{scripts[n]}" in block.splitlines() for block in run), \
            f"Step {n}: **Run** does not show 'bash steps/{scripts[n]}'"


def test_readme_parts_are_filled_in():
    """Every step, and the interpretation after Step 10, says something under each label."""
    sections = dict(_readme_sections())
    assert FIT_SECTION in sections, f"the page needs a '## {FIT_SECTION}' section"
    parts = {f"Step {n}": (body, STEP_LABELS) for n, body in _readme_steps().items()}
    parts[FIT_SECTION] = (sections[FIT_SECTION], FIT_LABELS)
    for name, (body, labels) in parts.items():
        at = [body.find(f"**{label}**") for label in labels]
        missing = [label for label, i in zip(labels, at) if i < 0]
        assert not missing, f"{name} lacks {missing}"
        assert at == sorted(at), f"{name}: the parts are not in the order {labels}"
        for label, start, end in zip(labels, at, at[1:] + [len(body)]):
            text = body[start + len(f"**{label}**"):end]
            assert re.search(r"[A-Za-z0-9]", text), f"{name}: nothing under **{label}**"


def test_readme_has_no_placeholders():
    found = re.findall(r"(?i:filled in after)|<!--|\bTODO\b|\bTBD\b", README.read_text())
    assert not found, f"placeholder text left on the page: {found}"


def test_main_readme_and_track1_doc_link_the_tutorial():
    for doc, link in ((ROOT / "README.md", "(examples/arabidopsis/)"),
                      (ROOT / "docs" / "track1-past-to-present.md", "(../examples/arabidopsis/)")):
        top = "\n".join(doc.read_text().splitlines()[:20])
        assert link in top, f"{doc.name}: no link to the tutorial near the top"
        assert (doc.parent / link.strip("()")).is_dir()


def test_readme_opens_with_the_headline_figure():
    opening = README.read_text().split("\n## ", 1)[0]
    m = re.search(r"!\[[^\]]*\]\((img/headline\.png)\)", opening)
    assert m, "the opening (before the first '## ' heading) does not show img/headline.png"
    assert _is_png(EX / m.group(1))


def test_readme_commands_match_scripts():
    for n, body in _readme_steps().items():
        script = next((EX / "steps").glob(f"{n:02d}_*.sh"))
        source = _join_continued(script.read_text())
        shown = 0
        for block in _bash_blocks(body):
            for line in _join_continued(block).splitlines():
                cmd = re.sub(r"^\w+=\$\(", "", line.strip())    # NODE=$($PRINTE ...) -> $PRINTE ...)
                if not cmd.startswith(TOOL_PREFIXES):
                    continue
                ends = [m.end() for m in re.finditer(re.escape(cmd), source)]
                assert ends, f"Step {n}: this command is not in {script.name}:\n{cmd}"
                # the whole command, not the start of a longer one
                assert any(source[i:i + 1] in ("", "\n", ")") for i in ends), \
                    f"Step {n}: a shortened copy of a {script.name} command:\n{cmd}"
                shown += 1
        assert shown, f"Step {n} shows none of the tool commands {script.name} runs"


def test_readme_images_exist():
    links = re.findall(r"""(?:\]\(|src=["'])(img/[^)"'\s]+)""", README.read_text())
    assert links, "the page shows no images"
    missing = [link for link in links if not (EX / link).is_file() or not (EX / link).stat().st_size]
    assert not missing, missing


def test_readme_links_resolve():
    text = README.read_text()
    links = re.findall(r"\]\(([^)\s]+)\)", text)
    local = [link.split("#")[0] for link in links if not re.match(r"[a-z]+:|#", link)]
    missing = [link for link in local if link and not (EX / link).exists()]
    assert not missing, missing
    # in-page links: GitHub's heading anchors (lower case, punctuation dropped, spaces to '-')
    no_code = re.sub(r"(?ms)^```.*?^```", "", text)
    anchors = {re.sub(r"[^\w\- ]", "", h.strip().lower()).replace(" ", "-")
               for h in re.findall(r"(?m)^#+ (.+)$", no_code)}
    broken = [link for link in links if link.startswith("#") and link[1:] not in anchors]
    assert not broken, broken


def _plain_blocks(text):
    """Code blocks without a language: what the page shows as output."""
    return re.findall(r"(?ms)^```\n(.*?)^```", text)


def _shown_in(lines, blocks):
    """True if `lines` appear one after another in one of `blocks`, spacing ignored."""
    want = [line.split() for line in lines if line.strip()]
    for block in blocks:
        got = [line.split() for line in block.splitlines() if line.strip()]
        if any(got[i:i + len(want)] == want for i in range(len(got) - len(want) + 1)):
            return True
    return False


def _youll_see(body):
    return body[body.find("**You'll see**"):body.find("**What it means**")]


def test_readme_shows_our_outputs():
    """What **You'll see** shows for Steps 1 and 3-10 is our output in expected/."""
    exp = EX / "expected"
    shown = {n: (exp / name).read_text().splitlines() for n, name in
             {3: "ltr_summary.tsv", 4: "ancestor.env", 5: "ratios.tsv",
              6: "burnin.stat", 7: "benchmark.txt", 10: "score_demo.txt"}.items()}
    sizes = {}
    for line in (exp / "genome_sizes.tsv").read_text().splitlines()[1:]:
        species, _, bp = line.split("\t")
        sizes.setdefault(species, []).append(int(bp))
    shown[1] = [f"{sp} {len(bps)} record(s) {sum(bps) / 1e6:.2f} Mb" for sp, bps in sizes.items()]
    # Step 8 prints the outcome of every run: columns 2-8 of work/search/training_data.tsv
    shown[8] = ["\t".join(line.split("\t")[1:8])
                for line in (exp / "demo_harvest.tsv").read_text().splitlines()]
    steps = _readme_steps()
    for n, lines in sorted(shown.items()):
        assert _shown_in(lines, _plain_blocks(_youll_see(steps[n]))), \
            f"Step {n}: **You'll see** does not show our output"


def test_readme_fit_table_matches_fit_checks():
    """The table under the fit section's **You'll see** is expected/fit_checks.tsv, rounded."""
    checks = {}
    for line in (EX / "expected" / "fit_checks.tsv").read_text().splitlines()[1:]:
        key, value = line.split("\t")[:2]
        checks[key] = float(value)
    rows = {"genome (Mb)": ("genome_bp", lambda v: f"{v / 1e6:.2f}"),
            "intact LTR-RTs": ("intact_ltr_rts", lambda v: f"{v:,.0f}"),
            "intact LTR-RT bp (Mb)": ("intact_ltr_bp", lambda v: f"{v / 1e6:.2f}"),
            "median p-distance": ("median_p_distance", lambda v: f"{v:.3f}"),
            "share of growth in intact LTR-RTs": ("growth_share_intact", lambda v: f"{v:.2f}")}
    body = dict(_readme_sections())[FIT_SECTION]
    blocks = _plain_blocks(_youll_see(body))
    assert blocks, "the fit section shows no table"
    shown = {}
    for line in blocks[0].splitlines()[1:]:
        if line.strip():
            *label, chis, best, on_target = line.split()
            shown[" ".join(label)] = [chis, best, on_target]
    assert sorted(shown) == sorted(rows), f"table rows: {sorted(shown)}"
    for label, (key, fmt) in rows.items():
        want = [fmt(checks[f"{key}_chis"]), fmt(checks[f"{key}_best_fit"]),
                f"{fmt(checks[f'{key}_on_target_min'])}–{fmt(checks[f'{key}_on_target_max'])}"]
        assert shown[label] == want, f"fit table, {label}: shows {shown[label]}, fit_checks.tsv gives {want}"


def test_readme_step9_lines_come_from_our_log():
    """Step 9 shows lines picked from its long log ('...' marks a gap), in the log's order."""
    log = [line.split() for line in (EX / "expected" / "log_excerpts.txt").read_text().splitlines()]
    blocks = _plain_blocks(_youll_see(_readme_steps()[9]))
    assert blocks, "Step 9: **You'll see** shows no output"
    i = 0
    for line in blocks[0].splitlines():
        if not line.strip() or line.strip() == "...":
            continue
        while i < len(log) and log[i] != line.split():
            i += 1
        assert i < len(log), f"Step 9: not in expected/log_excerpts.txt, or out of order: {line}"
        i += 1
