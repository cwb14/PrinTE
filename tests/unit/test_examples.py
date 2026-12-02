"""The Arabidopsis tutorial (examples/arabidopsis): its scripts parse, hold no
machine-specific paths, carry the tutorial's settings, its plots render, and its
page (README.md) shows each step in one layout with the scripts' real commands."""
import hashlib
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
    """A tiny LTR_peel-like table: '#' header, age in the column named p_dist."""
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


@pytest.mark.skipif(shutil.which("shellcheck") is None, reason="needs shellcheck on PATH")
def test_tutorial_scripts_pass_shellcheck():
    scripts = [EX / "config.sh", EX / "run_all.sh", *sorted((EX / "steps").glob("*.sh"))]
    r = subprocess.run(["shellcheck", "-S", "warning", "-x", *map(str, scripts)],
                       capture_output=True, text=True, cwd=EX)
    assert r.returncode == 0, r.stdout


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
    assert "ghcr.io/cwb14/ltr_peel:sha-d6516d4" in text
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
    _ltr_table(a, [0.0, 0.004, 0.012, 0.05, 0.3])
    _ltr_table(b, [0.002, 0.03])
    out = tmp_path / "ages.png"
    r = _plots("ages", "--ltr-tables", a, b, "--target", "Bbb", "-o", out, "-v")
    assert r.returncode == 0, r.stderr
    assert _is_png(out) and out.stat().st_size > 1000
    assert "Aaa: 5 LTR-RTs, 1 beyond 0.25" in r.stderr
    assert not list(tmp_path.glob("*.tmp*")), "temporary file left behind"
    r = _plots("ages", "--ltr-tables", a, b, "--target", "Ccc", "-o", out)
    assert r.returncode == 1 and "--target Ccc" in r.stderr and "Traceback" not in r.stderr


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


# Steps 1-4 as `plots.py fit` reads them, for a 3-tip tree: the tree, each tip's genome index,
# the ancestral sizes (R's node numbers: tips 1-3, then nodes 4-5) and the ancestral LTR bins
TREE3 = "(Chis:8.9,(Atha:5.1,Aare:5.1):3.8):0;\n"
SIZES_HEADER = ("node\trepresentative_tips\tlog10_est\tlog10_CI_lower\tlog10_CI_upper\tbp_est\t"
                "bp_CI_lower\tbp_CI_upper")
BINS_HEADER = ("stat_type\tnode\tclade_size\tclade_signature\tdescendant_tips\tbin_index\t"
               "bin_start\tbin_end\test\tCI_lower\tCI_upper")


def _ancestor_files(genomes, anc):
    genomes.mkdir(parents=True, exist_ok=True)
    anc.mkdir(parents=True, exist_ok=True)
    (genomes / "tree.nwk").write_text(TREE3)
    for tip, bp in (("Chis", 100000), ("Atha", 40000), ("Aare", 60000)):
        if not (genomes / f"{tip}.fa.fai").exists():
            (genomes / f"{tip}.fa.fai").write_text(f"chr1\t{bp}\t6\t60\t61\n")
    (anc / "ancestral_genome_size.ancestral_genome_sizes.tsv").write_text(
        SIZES_HEADER + "\n4\t(Chis, Atha)\t4.8\t4.7\t4.9\t63000\t50000\t80000\n"
        "5\t(Atha, Aare)\t4.7\t4.6\t4.8\t50000\t40000\t62000\n")
    rows = [BINS_HEADER]
    for node, tips, ests in ((4, "Aare;Atha;Chis", (3.4, 5.2, -0.4, 1.6)),
                             (5, "Aare;Atha", (7.6, 2.2, 4.4, -1.0))):
        for i, ((lo, hi), est) in enumerate(zip(((0, 0), (1e-7, 0.01), (0.01, 0.02), (0.02, 0.03)), ests)):
            rows.append(f"bin_count\t{node}\t{tips.count(';') + 1}\t-\t{tips}\t{i}\t{lo}\t{hi}\t{est}\t0\t9")
    (anc / "ancestral_summary_bins.tsv").write_text("\n".join(rows) + "\n")


def test_plots_fit_smoke(tmp_path):
    _ancestor_files(tmp_path / "genomes", tmp_path / "anc")
    full = tmp_path / "composite_full.tsv"
    _composite(full, [("1e-11", "2e-12", 40, 3, 76900000, 0.31),
                      ("3e-11", "1e-11", 55, 5, 77200000, 0.12),
                      ("8e-12", "5e-13", 70, 0, 77500000, 0.45),
                      ("5e-10", "1e-15", 90, 9, 0, 0.55)])
    ref, best = tmp_path / "Chis_depth0_clean_ltr.tsv", tmp_path / "best.tsv"
    _ltr_table(ref, [0.0, 0.01, 0.02, 0.04, 0.08])
    _ltr_table(best, [0.0, 0.012, 0.03])
    out = tmp_path / "fit.png"
    args = ["fit", "--tree", tmp_path / "genomes" / "tree.nwk",
            "--sizes", tmp_path / "anc" / "ancestral_genome_size.ancestral_genome_sizes.tsv",
            "--fai-dir", tmp_path / "genomes", "--bins", tmp_path / "anc" / "ancestral_summary_bins.tsv",
            "--ancestor", "Chis", "Atha", "--target", "Chis", "--composite", full,
            "--ref-tsv", ref, "--best-tsv", best, "-o", out]
    r = _plots(*args, "-v")
    assert r.returncode == 0, r.stderr
    assert _is_png(out) and "best fit: insertion rate 3e-11" in r.stdout
    assert "landscape: log10 insertion" in r.stderr and "no landscape" not in r.stderr
    assert not list(tmp_path.glob("*.tmp*")), "temporary file left behind"
    # Your runs are printed after the table, best first, ranked among the 3 scored runs above
    # (0.12, 0.31, 0.45; the 0.55 run is not scored): 0.31 ties one, so it ranks 2nd, as
    # 1 + the runs scoring strictly lower; 0.5 ranks 4th of 4; your run not scored is skipped
    yours = tmp_path / "composite_yours.tsv"
    _composite(yours, [("6e-12", "3e-13", 60, 4, 77300000, 0.5), ("2e-11", "4e-12", 35, 2, 77100000, 0.31),
                       ("5e-10", "1e-15", 90, 9, 0, 0.05)])
    r = _plots(*args, "--yours", yours)
    assert r.returncode == 0, r.stderr
    assert r.stdout.splitlines()[-3:] == [
        "your run (insertion 2e-11, deletion 4e-12): score 0.31, would rank 2 of 4 in the full search",
        "your run (insertion 6e-12, deletion 3e-13): score 0.5, would rank 4 of 4 in the full search",
        f"wrote {out}"]
    yours.write_text(COMPOSITE_HEADER + "\n")           # no scored run of your own: nothing printed
    r = _plots(*args, "--yours", yours)
    assert r.returncode == 0 and "your run" not in r.stdout, r.stderr
    # Fewer than 3 scored runs: no landscape, as Step 10 draws no fit maps, though 5 runs could
    # span one; the rest is drawn
    _composite(full, [("1e-11", "2e-12", 40, 3, 76900000, 0.31), ("3e-11", "1e-11", 55, 5, 77200000, 0.12),
                      ("5e-10", "1e-15", 90, 9, 0, 0.55), ("2e-12", "3e-10", 10, 1, 0, 0.55),
                      ("4e-10", "6e-17", 30, 2, 0, 0.55)])
    out.unlink()
    r = _plots(*args)
    assert r.returncode == 0, r.stderr
    assert "no landscape (panel c left blank): 2 scored run(s)" in r.stderr
    assert "Traceback" not in r.stderr and _is_png(out)
    # A sizes table made from another tree is refused, without a traceback
    (tmp_path / "anc" / "ancestral_genome_size.ancestral_genome_sizes.tsv").write_text(
        SIZES_HEADER + "\n4\t(Atha, Aare)\t4.8\t4.7\t4.9\t63000\t50000\t80000\n"
        "5\t(Chis, Atha)\t4.7\t4.6\t4.8\t50000\t40000\t62000\n")
    r = _plots(*args)
    assert r.returncode == 1 and "made from it" in r.stderr and "Traceback" not in r.stderr


def test_plots_fit_refuses_bad_numbers(tmp_path):
    """A value that is not a number in --bins, --sizes or the best fit's counts, and a score
    table without runs or without a scored run, each end in one line, before any drawing."""
    _ancestor_files(tmp_path / "genomes", tmp_path / "anc")
    sizes = tmp_path / "anc" / "ancestral_genome_size.ancestral_genome_sizes.tsv"
    bins = tmp_path / "anc" / "ancestral_summary_bins.tsv"
    full, ref = tmp_path / "composite_full.tsv", tmp_path / "Chis_depth0_clean_ltr.tsv"
    _ltr_table(ref, [0.0, 0.01, 0.02])
    runs = [("1e-11", "2e-12", 40, 3, 76900000, 0.31), ("3e-11", "1e-11", 55, 5, 77200000, 0.12),
            ("8e-12", "5e-13", 70, 0, 77500000, 0.45)]
    out = tmp_path / "fit.png"

    def fit():
        return _plots("fit", "--tree", tmp_path / "genomes" / "tree.nwk", "--sizes", sizes,
                      "--fai-dir", tmp_path / "genomes", "--bins", bins, "--ancestor", "Chis", "Atha",
                      "--target", "Chis", "--composite", full, "--ref-tsv", ref, "--best-tsv", ref,
                      "-o", out)

    def refused(why):
        r = fit()
        assert r.returncode == 1 and why in r.stderr, r.stderr
        assert len(r.stderr.splitlines()) == 1 and "Traceback" not in r.stderr and not out.exists()

    _composite(full, runs)
    assert fit().returncode == 0
    out.unlink()
    good = bins.read_text()
    bins.write_text(good.replace("\t5.2\t", "\tabc\t", 1))
    refused("is not a number")
    bins.write_text(good)
    good = sizes.read_text()
    sizes.write_text(good.replace("\t63000\t", "\tNA\t"))
    refused("bp_est 'nan' is not a size above 0")
    sizes.write_text(good)
    full.write_text(full.read_text().replace("\t6\t5\t3600\t3000\t77000000\t77200000\t",
                                             "\tNA\t5\t3600\t3000\t77000000\t77200000\t"))
    refused("the best fit's ref_ltr_rt_count or exp_ltr_rt_count is not a number")
    full.write_text(COMPOSITE_HEADER + "\n")
    refused("the score table holds no runs")
    _composite(full, [(i, d, s, k, 0, c) for i, d, s, k, _, c in runs])
    refused("no run was scored")


# Lays out `plots.py fit` in a separate python (its style settings stay there) and prints, in
# inches: the figure size, the tip labels' boxes, e-h's tick labels' boxes, d's x label box and
# the height of the target's name
LAYOUT_PROBE = """
import argparse, importlib.util, json, sys
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("plots", sys.argv[1])
p = importlib.util.module_from_spec(spec)
spec.loader.exec_module(p)
a = argparse.Namespace(**json.loads(sys.argv[2]))
p.setup_style()
fig, _ = p.fit_figure(p.load_fit(a), a.target, a.xmax)
fig.canvas.draw()
r = fig.canvas.get_renderer()
box = lambda t: [v / fig.dpi for v in t.get_window_extent(r).extents]
name = box(fig.text(0, 0, a.target, fontsize=p.FS_TICK))
print(json.dumps(dict(size=list(fig.get_size_inches()),
                      tips=sorted(box(t) for t in fig.axes[0].texts if t.get_text() in a.tips),
                      names=[box(ax.get_xticklabels()[0]) for ax in fig.axes[-4:]],
                      d_label=box(fig.axes[-5].xaxis.label), name_h=name[3] - name[1])))
"""


def _fit_layout(tmp_path, n_tips, name):
    """The layout of `plots.py fit` for a ladder tree of n_tips tips named name + 2 digits,
    the last tip the target."""
    p = _plots_module()
    tips = [f"{name}{i:02d}" for i in range(n_tips)]
    newick = f"{tips[0]}:1"
    for i, tip in enumerate(tips[1:], 1):
        newick = f"({newick},{tip}:{i + 1}):1"
    newick = newick[:-2] + ";"
    tmp_path.mkdir()
    (tmp_path / "tree.nwk").write_text(newick + "\n")
    for i, tip in enumerate(tips):
        (tmp_path / f"{tip}.fa.fai").write_text(f"chr1\t{100000 + 1000 * i}\t6\t60\t61\n")
    internal = [n for n in p.parse_newick(newick).preorder() if n.children]
    (tmp_path / "sizes.tsv").write_text(SIZES_HEADER + "\n" + "".join(
        f"{n_tips + 1 + k}\t({', '.join(p.listed_tips(n)[:2])})\t5\t4\t6\t{90000 + 500 * k}\t1\t2\n"
        for k, n in enumerate(internal)))
    (tmp_path / "bins.tsv").write_text(BINS_HEADER + "\n" + "".join(          # the root's bins
        f"bin_count\t{n_tips + 1}\t{n_tips}\t-\t{';'.join(tips)}\t{i}\t{lo}\t{hi}\t{est}\t0\t9\n"
        for i, (lo, hi, est) in enumerate(((0, 0, 3), (0, 0.01, 9), (0.01, 0.02, 4)))))
    _composite(tmp_path / "composite.tsv", [("1e-11", "2e-12", 40, 3, 76900000, 0.31),
                                             ("3e-11", "1e-11", 55, 5, 77200000, 0.12),
                                             ("8e-12", "5e-13", 70, 0, 77500000, 0.45),
                                             ("5e-10", "1e-15", 90, 9, 0, 0.55)])
    _ltr_table(tmp_path / "ref.tsv", [0.0, 0.01, 0.02, 0.04])
    args = dict(tree=str(tmp_path / "tree.nwk"), sizes=str(tmp_path / "sizes.tsv"),
                fai_dir=str(tmp_path), bins=str(tmp_path / "bins.tsv"), ancestor=tips[-2:],
                target=tips[-1], composite=str(tmp_path / "composite.tsv"),
                ref_tsv=str(tmp_path / "ref.tsv"), best_tsv=str(tmp_path / "ref.tsv"),
                yours=None, xmax=0.25, tips=tips)
    r = subprocess.run([sys.executable, "-c", LAYOUT_PROBE, str(EX / "plots.py"), json.dumps(args)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.loads(r.stdout)


def test_plots_fit_layout_fits_many_tips_and_a_long_name(tmp_path):
    """The tree grows with its tips so their labels never overlap, and e-h write the target at
    45 degrees, as Fig. 7m-p: a 20-character name stays inside the page and clear of its
    neighbors and of d's axis label. Five tips and a short name keep the tutorial's layout."""
    p = _plots_module()
    small = _fit_layout(tmp_path / "small", 5, "Chis")
    assert small["size"] == pytest.approx([p.FIG_W, p.TOP_PAD + p.B_H + p.ROW_GAP + p.ROW_H + p.BOTTOM_PAD])
    big = _fit_layout(tmp_path / "big", 20, "Long_species_name_")       # names of 20 characters
    tips = big["tips"]
    assert len(tips) == 20 and all(b[1] >= a[3] for a, b in zip(tips, tips[1:])), "tip labels overlap"
    width, height = big["size"]
    names = big["names"]
    assert all(0 <= x0 and 0 <= y0 and x1 <= width and y1 <= height for x0, y0, x1, y1 in names)
    assert all(a[2] < b[0] for a, b in zip(names, names[1:])), "e-h names overlap"
    x0, y0, x1, y1 = names[0]
    assert x1 - x0 == pytest.approx(y1 - y0, rel=0.05), "e's name is not at 45 degrees"
    # d's axis label ends above the top edge of e's name, which runs down-left at 45 degrees
    # from its top corner
    label = big["d_label"]
    assert label[1] > y1 - (x1 - big["name_h"] / 2 ** 0.5 - label[2])


def test_plots_landscape_window():
    """Panel c's view: 2 decades around the best fit on each axis, widened to every best-5% run,
    and clipped to the runs' range."""
    import pandas as pd
    p = _plots_module()
    df = pd.DataFrame([dict(insertion_rate=10.0 ** x, deletion_rate=10.0 ** y, exp_genome_size=7.7e7,
                            Composite=1 + abs(x + 11) + abs(y + 13) / 10)
                       for x in range(-15, -6) for y in range(-17, -8)])

    def window(best, top):
        fig, ax = p.plt.subplots()
        try:
            return [round(v, 6) for v in p.plot_contour(ax, df, pd.Series(best), pd.DataFrame(top))[1][:4]]
        finally:
            p.plt.close(fig)

    best = dict(insertion_rate=1e-11, deletion_rate=1e-13)
    assert window(best, [best]) == [-13, -9, -15, -11]                       # +/- 2 decades
    assert window(best, [best, dict(insertion_rate=1e-8, deletion_rate=1e-16)]) == [-13, -8, -16, -11]
    edge = dict(insertion_rate=1e-14, deletion_rate=1e-16)
    assert window(edge, [edge]) == [-15, -12, -17, -14]                      # clipped at -15, -17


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


FAKE_APPTAINER = """#!/usr/bin/env bash
[[ $1 == exec ]] || { echo "fake apptainer: exec only" >&2; exit 1; }
shift
while [[ $1 == -* ]]; do case $1 in -B|--bind) shift 2 ;; *) shift ;; esac; done
shift
exec "$@"
"""
FAKE_TRACK1 = f"""#!/usr/bin/env bash
exec {sys.executable} -c "import sys; from printe.util.track1 import main; sys.exit(main())" "$@"
"""


def _step02_env(tmp_path):
    """A PATH where `apptainer exec <image> CMD` just runs CMD, and printe-track1 is this checkout's."""
    fake = tmp_path / "fakebin"
    fake.mkdir()
    for name, body in (("apptainer", FAKE_APPTAINER), ("printe-track1", FAKE_TRACK1)):
        (fake / name).write_text(body)
        (fake / name).chmod(0o755)
    return {"PATH": f"{fake}:/usr/bin:/bin", "HOME": os.environ.get("HOME", "/tmp"),
            "PYTHONPATH": str(ROOT / "src")}


def _step02(ex, env, **extra):
    return subprocess.run(["bash", str(ex / "steps" / "02_check_tree.sh")], capture_output=True,
                          text=True, env={**env, **extra})


@linux_only
def test_step_02_validates_ancestor_and_target_before_marking_the_step_done(tmp_path):
    ex = _example_copy(tmp_path)
    genomes = ex / "work" / "genomes"
    for tip in "Atha Aare Ahal Alyr Chis".split():
        (genomes / f"{tip}.fa").write_text(">c\nACGT\n")
    env = _step02_env(tmp_path)
    r = _step02(ex, env, TARGET="Chiss")
    assert r.returncode != 0 and "Chiss" in r.stdout + r.stderr, r.stdout + r.stderr
    assert not (genomes / "tree.nwk").exists(), "the step was marked done after a bad TARGET"
    again = _step02(ex, env, TARGET="Chiss")              # not "already done": it fails again
    assert again.returncode != 0 and "already done" not in again.stdout
    ok = _step02(ex, env)
    assert ok.returncode == 0, ok.stdout + ok.stderr
    assert "million years" in ok.stdout and (genomes / "tree.nwk").is_file()
    assert not (genomes / "tree.nwk.tmp").exists()


@linux_only
def test_run_all_rejects_unknown_option():
    r = subprocess.run(["bash", str(EX / "run_all.sh"), "--frm", "03"],
                       capture_output=True, text=True)
    assert r.returncode != 0
    assert "--from" in r.stderr


# ---- the platform check: run_all.sh and step 00 stop before writing anything when this
# computer cannot run the tutorial (not Linux, no Apptainer, a standard tool missing)

PLATFORM_TOOLS = ("curl", "awk", "gzip", "md5sum", "sha256sum", "tar")


def _platform_bin(tmp_path, os_name="Linux", tools=PLATFORM_TOOLS, runners=("apptainer",)):
    """A PATH holding only a stand-in uname, the given tools and image runners, and the
    real dirname that config.sh needs."""
    b = tmp_path / "platform_bin"
    b.mkdir()
    (b / "dirname").symlink_to(shutil.which("dirname"))
    stubs = {"uname": f"#!/bin/sh\necho {os_name}\n"}
    stubs.update({name: "#!/bin/sh\nexit 0\n" for name in (*tools, *runners)})
    for name, body in stubs.items():
        (b / name).write_text(body)
        (b / name).chmod(0o755)
    return b


def _check_platform(bindir, **extra_env):
    script = f'source "{EX / "config.sh"}"\ncheck_platform\necho "passed: $PRINTE"'
    env = {"PATH": str(bindir), "HOME": os.environ.get("HOME", "/tmp"), **extra_env}
    return subprocess.run(["/bin/bash", "-c", script], capture_output=True, text=True, env=env)


def _fresh_example(tmp_path):
    ex = tmp_path / "arabidopsis"
    shutil.copytree(EX, ex, ignore=shutil.ignore_patterns("work", "*.sif", "full_results"))
    return ex


@pytest.mark.parametrize("entry", [["run_all.sh"], ["steps/00_get_tools.sh"]])
def test_tutorial_stops_on_macos_before_writing_anything(tmp_path, entry):
    ex = _fresh_example(tmp_path)
    bindir = _platform_bin(tmp_path, os_name="Darwin")
    r = subprocess.run(["/bin/bash", *[str(ex / e) for e in entry]], capture_output=True,
                       text=True, env={"PATH": str(bindir), "HOME": os.environ.get("HOME", "/tmp")})
    assert r.returncode == 1, r.stdout + r.stderr
    assert "Linux" in r.stderr and "not on macOS" in r.stderr and "Nothing was changed" in r.stderr
    assert "README.md" in r.stderr
    assert not (ex / "work").exists(), "the check wrote work/ before stopping"


def test_run_all_hands_species_lists_set_from_the_shell_to_the_steps(tmp_path):
    # SPECIES and ANCESTOR are arrays in config.sh, and bash does not pass arrays to the step
    # scripts: a list set for one run was dropped and the steps ran on the defaults
    ex = _fresh_example(tmp_path)
    shutil.rmtree(ex / "steps")
    (ex / "steps").mkdir()
    (ex / "steps" / "01_show.sh").write_text(
        'source "$(dirname "$0")/../config.sh"\n'
        'echo "species=${SPECIES[*]} n=${#SPECIES[@]} ancestor=${ANCESTOR[*]}"\n')
    path = f"{_platform_bin(tmp_path)}{os.pathsep}{os.environ['PATH']}"
    home = os.environ.get("HOME", "/tmp")
    own = subprocess.run(["/bin/bash", str(ex / "run_all.sh")], capture_output=True, text=True,
                         env={"PATH": path, "HOME": home,
                              "SPECIES": "SpA SpB SpC", "ANCESTOR": "SpA SpB"})
    assert own.returncode == 0, own.stdout + own.stderr
    assert "species=SpA SpB SpC n=3 ancestor=SpA SpB" in own.stdout
    default = subprocess.run(["/bin/bash", str(ex / "run_all.sh")], capture_output=True,
                             text=True, env={"PATH": path, "HOME": home})
    assert "species=Atha Aare Ahal Alyr Chis n=5 ancestor=Chis Atha" in default.stdout


def test_tutorial_names_the_fixes_when_apptainer_is_missing(tmp_path):
    r = _check_platform(_platform_bin(tmp_path, runners=()))
    assert r.returncode == 1
    assert "module load apptainer" in r.stderr and "APPTAINER=/path/to/apptainer" in r.stderr
    assert "passed" not in r.stdout


def test_tutorial_finds_apptainer_by_path_or_uses_singularity(tmp_path):
    full = tmp_path / "elsewhere" / "apptainer"
    full.parent.mkdir()
    full.write_text("#!/bin/sh\nexit 0\n")
    full.chmod(0o755)
    by_path = _check_platform(_platform_bin(tmp_path, runners=()), APPTAINER=str(full))
    assert by_path.returncode == 0, by_path.stderr
    assert f"passed: env -u LD_PRELOAD {full} exec -B" in by_path.stdout
    (tmp_path / "platform_bin").rename(tmp_path / "used")
    singularity = _check_platform(_platform_bin(tmp_path, runners=("singularity",)))
    assert singularity.returncode == 0, singularity.stderr
    assert "passed: env -u LD_PRELOAD singularity exec -B" in singularity.stdout


def test_tutorial_names_missing_standard_tools(tmp_path):
    r = _check_platform(_platform_bin(tmp_path, tools=("curl", "awk", "gzip", "tar")))
    assert r.returncode == 1
    assert "md5sum sha256sum" in r.stderr and "Nothing was changed" in r.stderr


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
    for var in ("BINDS", "PRINTE_SIF", "LTR_PEEL_SIF"):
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


def test_plots_tree_palette_and_layout():
    """Panel a as phytools contMap draws it: the palette runs from red (smallest) to blue
    (largest); the first tip is at the bottom and a node midway between its children."""
    import numpy as np
    from matplotlib.colors import rgb_to_hsv
    p = _plots_module()
    palette = p.rainbow()
    assert len(palette) == 1001
    assert np.allclose(palette[0], [1, 0, 0]) and np.allclose(palette[-1], [0.2, 0, 1])
    assert (np.diff(rgb_to_hsv(palette)[:, 0]) > 0).all()
    root = p.parse_newick(TREE3)
    at = {(n.name or ",".join(p.listed_tips(n))): (round(n.x, 6), n.y) for n in root.preorder()}
    assert at == {"Chis,Atha,Aare": (0, 1.75), "Chis": (8.9, 1), "Atha,Aare": (3.8, 2.5),
                  "Atha": (8.9, 2), "Aare": (8.9, 3)}
    for bad in ("(A:1,B:1)", "(A:1,B:1));", "((A:1,B:1);", "(A:1,B:x);", "(A:1,A:1);"):
        with pytest.raises(p.PlotError):
            p.parse_newick(bad)


def test_plots_node_sizes_match_the_tree(tmp_path):
    """Step 4 names each node by R's number and its first two tips as phytools lists them.
    On a balanced tree the root's two tips, (A, B), share a younger ancestor, so a node is
    found by its number and checked against its tips; a table from another tree is refused."""
    p = _plots_module()
    root = p.parse_newick("((A:1,B:1):1,(C:1,D:1):1):0;")
    assert p.mrca(root, ["A", "B"]) is not root and p.mrca(root, ["B", "C"]) is root
    table = tmp_path / "sizes.tsv"
    table.write_text("node\trepresentative_tips\tbp_est\n5\t(A, B)\t10\n6\t(A, B)\t20\n7\t(C, D)\t30\n")
    got = {"".join(sorted(t.name for t in n.tips())): bp for n, bp in p.node_sizes(root, table).items()}
    assert got == {"ABCD": 10, "AB": 20, "CD": 30}
    table.write_text("node\trepresentative_tips\tbp_est\n5\t(A, B)\t10\n6\t(C, D)\t20\n7\t(A, B)\t30\n")
    with pytest.raises(p.PlotError, match="made from it"):
        p.node_sizes(root, table)


def test_plots_best_5_percent_drops_runs_not_scored():
    """Fig. 7m-p's set: Composite <= its 5th percentile over all runs, then the runs not scored
    (exp_genome_size 0: no LTR-RT table, score imputed) dropped."""
    import pandas as pd
    p = _plots_module()
    rows = [dict(insertion_rate=1e-11 * (1 + i / 100), deletion_rate=1e-14, solo_ratio=50,
                 length_bias=5, exp_genome_size=7.7e7, Composite=1.0 + i) for i in range(40)]
    rows += [dict(insertion_rate=5e-10, deletion_rate=1e-15, solo_ratio=90, length_bias=9,
                  exp_genome_size=0, Composite=0.5)] * 2
    df = pd.DataFrame(rows)
    best = p.best_fit(df)
    assert best.Composite == 1.0
    top = p.q_load_summary(df)
    # 5th percentile of all 42 runs = 1.05, so 3 runs, of which 2 are not scored
    assert list(top.Composite) == [1.0] and list(top.solo_ratio) == [50]


def test_plots_bar_length():
    """The color bar under the tree, as Step 4's R script draws it: the tree height to a whole
    number, or under 1 to one significant digit, so a young tree keeps its bar."""
    p = _plots_module()
    got = {h: p.bar_length(h) for h in (8.9, 2.5, 1.0, 0.999, 0.94, 0.34, 0.05)}
    assert got == {8.9: 9, 2.5: 2, 1.0: 1, 0.999: 1, 0.94: 0.9, 0.34: 0.3, 0.05: 0.05}
    assert [str(got[h]) for h in (8.9, 0.999, 0.34)] == ["9", "1", "0.3"]


def test_plots_ancestor_bins_keep_their_total(tmp_path):
    """Panel b: the ancestor's bins chosen by its tips, counts rounded with negatives set to 0,
    and the zero-width first bin (identical LTRs) folded into the next one."""
    p = _plots_module()
    _ancestor_files(tmp_path / "genomes", tmp_path / "anc")
    bins = tmp_path / "anc" / "ancestral_summary_bins.tsv"
    assert list(p.read_ancestor_bins(bins, ["Atha", "Aare"])[2]) == [8, 2, 4, 0]   # the younger node
    starts, ends, counts = p.read_ancestor_bins(bins, ["Chis", "Atha", "Aare"])
    assert list(counts) == [3, 5, 0, 2]
    s, e, c = p.merge_zero_bins(starts, ends, counts)
    assert list(c) == [8, 0, 2] and c.sum() == counts.sum()
    assert list(s) == [0, 0.01, 0.02] and list(e) == [0.01, 0.02, 0.03]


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
    """Chis genome index and LTR table, the tree and ancestor that step 10's figure draws, and
    work/search as step 8 and 9 leave it. runs: (ins, del, sr, k, pdists or None); None = not
    re-annotated."""
    w = ex / "work"
    (w / "genomes" / "Chis.fa.fai").write_text("chr1\t60000\t6\t60\t61\nchr2\t40000\t61007\t60\t61\n")
    _ancestor_files(w / "genomes", w / "anc")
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


def _bundle(ex, tmp_path, manifest, runs, all_runs=None):
    """Our full results: a folder per run on target (runs), manifest.tsv and, unless None,
    all_runs.tsv listing every run of the search, (ins, del, sr, k, outcome), with the CRLF
    lines harvest writes."""
    src = tmp_path / "bundle"
    src.mkdir()
    if manifest is not None:
        (src / "manifest.tsv").write_text("target\tancestor\tge\n" + "\t".join(manifest) + "\n")
    for ins, dl, sr, k, pdists in runs:
        d = src / RUN.format(ins, dl, sr, k)
        d.mkdir()
        (d / f"gen{GE}_final.fasta.fai").write_text("chr1\t60500\t6\t60\t61\nchr2\t39900\t61520\t60\t61\n")
        _ltr_table(d / f"gen{GE}_LTR_depth0_clean_ltr.tsv", pdists)
    if all_runs is not None:
        lines = ["round\tins\tdel\tsr\tk\tgenome_size\tsource\tdirection\tr2\tpi_lo\tpi_hi\tweight"]
        lines += [f"0\t{ins}\t{dl}\t{sr}\t{k}\t100000\tcompleted\t{outcome}\t\t\t\t1.0"
                  for ins, dl, sr, k, outcome in all_runs]
        (src / "all_runs.tsv").write_bytes(("\r\n".join(lines) + "\r\n").encode())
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


def _fake_curl_404(tmp_path):
    """A curl that answers like GitHub for a release file not attached (yet): HTTP 404, exit 22."""
    curl = tmp_path / "fakebin" / "curl"
    curl.parent.mkdir(exist_ok=True)
    curl.write_text("#!/bin/sh\nprintf 404\necho 'curl: (22) The requested URL returned error: 404' >&2\nexit 22\n")
    curl.chmod(0o755)


@linux_only
@pytest.mark.parametrize("why", ["unpublished", "offline"])
def test_step10_scores_your_own_search_when_full_results_cannot_be_had(tmp_path, why):
    """Before a release attaches the file (404), or without internet, the step does not fail at
    the end of a long run: it scores your own search and says why, and how to add ours."""
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, THREE_RUNS)
    (ex / "full_results").mkdir()
    (ex / "full_results" / "full_results.sha256").write_text("0" * 64 + "  full_results.tar.gz\n")
    env = _fake_env(tmp_path, BUNDLE_URL=f"file://{tmp_path}/no_such_file.tar.gz")
    if why == "unpublished":
        _fake_curl_404(tmp_path)
    r = subprocess.run(["bash", str(ex / "steps" / "10_score.sh")], capture_output=True, text=True, env=env)
    out = r.stdout + r.stderr
    assert r.returncode == 0, out
    assert "scores your own search alone" in out and "ERROR" not in out and "curl:" not in out
    assert ("not published" in out) == (why == "unpublished")
    assert ("rm -rf work/score && bash run_all.sh --from 10" in out) == (why == "offline")
    assert len((ex / "work" / "score" / "composite_full.tsv").read_text().splitlines()) == 4
    assert not list((ex / "work").glob("full_results.tar.gz*"))


@linux_only
@pytest.mark.parametrize("case, code", [("ready", 0), ("full1", 1), ("no_checksum", 1),
                                        ("unpublished", 2), ("offline", 3), ("bad_checksum", 4)])
def test_get_full_results_says_what_happened(tmp_path, case, code):
    ex = _example_copy(tmp_path)
    bundle = tmp_path / "served.tar.gz"
    bundle.write_bytes(b"our full results")
    digest = hashlib.sha256(bundle.read_bytes()).hexdigest()
    if case != "no_checksum":
        (ex / "full_results").mkdir()
        (ex / "full_results" / "full_results.sha256").write_text(
            ("0" * 64 if case == "bad_checksum" else digest) + "  full_results.tar.gz\n")
    url = f"file://{tmp_path}/no_such_file.tar.gz" if case == "offline" else f"file://{bundle}"
    env = _fake_env(tmp_path, BUNDLE_URL=url, FULL="1" if case == "full1" else "0")
    if case == "unpublished":
        _fake_curl_404(tmp_path)
    r = subprocess.run(["bash", "-c", f'source "{ex}/config.sh"; get_full_results; echo "rc=$? $BUNDLE"'],
                       capture_output=True, text=True, env=env)
    assert f"rc={code} " in r.stdout, r.stdout + r.stderr
    got = ex / "work" / "full_results.tar.gz"
    assert got.exists() == (case == "ready")      # a download that failed or was bad is not kept
    if case == "ready":
        assert r.stdout.strip().endswith(str(got))
    assert not list((ex / "work").glob("*.part"))


def test_step1_downloads_full_results_for_step10():
    text = (EX / "steps" / "01_get_genomes.sh").read_text()
    assert "get_full_results" in text
    assert "get_full_results" in (EX / "steps" / "10_score.sh").read_text()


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
    assert "would rank" not in out              # your runs are the search itself


@linux_only
@pytest.mark.parametrize("listed", [True, False], ids=["with_all_runs", "without_all_runs"])
def test_step10_scores_matching_full_results_and_your_runs(tmp_path, listed):
    """Our full results, and your runs scored next to them. The download holds only the runs
    on target; each run of all_runs.tsv it lacks (off target) gets an empty folder, so
    printe-score scores it as for us, with the worst score. A download without all_runs.tsv
    is scored as it is."""
    ex = _example_copy(tmp_path)
    _scoring_inputs(ex, THREE_RUNS[:1] + [("5e-11", "1e-13", 20, 5, None)])
    off = ("7e-10", "3e-16", 55, 4)
    every_run = [(*run[:4], "hit") for run in THREE_RUNS] + [(*off, "too_large")]
    _bundle(ex, tmp_path, ("Chis", "Chis,Atha", str(GE)), THREE_RUNS, every_run if listed else None)
    r = subprocess.run(["bash", str(ex / "steps" / "10_score.sh")], capture_output=True,
                       text=True, env=_fake_env(tmp_path))
    out = r.stdout + r.stderr
    assert r.returncode == 0, out
    score = ex / "work" / "score"
    rows = [line.split("\t") for line in (score / "composite_full.tsv").read_text().splitlines()[1:]]
    scored = [float(row[19]) for row in rows if row[9] != "0"]
    imputed = [row for row in rows if row[9] == "0"]
    assert len(scored) == 3
    if listed:                                 # the run off target, with the worst score
        assert [row[:4] for row in imputed] == [list(map(str, off))]
        assert float(imputed[0][19]) == pytest.approx(max(scored) + 0.1)
    else:
        assert imputed == []
    yours = (score / "composite_yours.tsv").read_text().splitlines()
    assert len(yours) == 3                     # header + 1 scored + 1 not re-annotated
    assert "Your runs" in out and _is_png(score / "fit.png") and "no landscape" not in out
    # the scored one is ranked among our 3 scored runs; the other is not ranked
    assert out.count("would rank") == 1 and "of 4 in the full search" in out


def test_step10_breaks_score_ties_in_file_order():
    """The best fit drawn in d is the first of tied runs in the score table, as the star and
    e-h (plots.py best_fit) take it: a stable sort, not a whole-line tiebreak."""
    text = (EX / "steps" / "10_score.sh").read_text()
    assert text.count("sort -s -t$'\\t' -k20,20g") == 2 and "| sort -t$'\\t'" not in text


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


# Stands in for printe-grid init: writes the search state and a launcher that records the
# run folders still there, then stops step 8 before any run starts.
FAKE_GRID_INIT = """#!/usr/bin/env bash
[[ $1 == init ]] || { echo "fake printe-grid: init only" >&2; exit 1; }
mkdir -p slurm_grid
echo '{"round": 0}' > search_state.json
printf 'ins\\tdel\\tsr\\tk\\n' > slurm_grid/combos.tsv
printf '%s\\n' 'ls -d insertion_rates_* > kept_runs.txt' 'exit 3' > slurm_grid/submit_array.sh
"""


@linux_only
def test_step8_restarts_only_runs_that_neither_completed_nor_stopped_early(tmp_path):
    """Step 8 reads a run's status as printe-grid does, from its pipeline.log after the last
    "=== Resumed" line: a run resumed after it completed, and not finished since, starts
    again; a completed run and one that stopped early (which then prints the completion
    line too) are kept."""
    ex = _example_copy(tmp_path)
    g = ex / "work" / "genomes"
    (g / "tree.nwk").write_text("((Chis:8.9,Atha:8.9):1.5,Aare:10.4);\n")
    (g / "Chis.fa.fai").write_text("chr1\t77065948\t6\t60\t61\n")
    done, resumed = "Pipeline completed at Thu Nov 19 2026\n", "=== Resumed at Fri Nov 20 2026 ===\n"
    logs = {"1": done,                                                  # completed
            "2": "Stopping at generation 5\n" + done,                   # stopped early
            "3": done + resumed + "Projection ...\n",                   # resumed, not finished
            "4": None,                                                  # no log yet
            "5": "Projection ...\n",                                    # running or failed
            "6": "Confidently above target (hard breach). Stopping at iteration 3.\n" + done,
            "7": "Stopping at generation 5\n" + done + resumed + done}  # resumed and completed
    search = ex / "work" / "search"
    for k, log in logs.items():
        d = search / f"insertion_rates_1e-11_deletion_rates_1e-12_solo_ratio_50_length_bias_{k}"
        d.mkdir(parents=True)
        if log is not None:
            (d / "pipeline.log").write_text(log)
    stub = tmp_path / "stubbin"
    stub.mkdir()
    (stub / "printe-grid").write_text(FAKE_GRID_INIT)
    (stub / "printe-grid").chmod(0o755)
    env = _fake_env(tmp_path, FULL="0", PYTHONPATH=str(ROOT / "src"))
    env["PATH"] = f"{stub}:{env['PATH']}"
    r = subprocess.run(["bash", str(ex / "steps" / "08_evolve.sh")], capture_output=True,
                       text=True, env=env)
    assert r.returncode == 3, r.stdout + r.stderr            # stopped by the stand-in launcher
    kept = sorted(ln.rsplit("_", 1)[1] for ln in (search / "kept_runs.txt").read_text().split())
    assert kept == ["1", "2", "6", "7"]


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
    assert 'for tip in "${SPECIES[@]}"; do TABLES+=("../ltr/${tip}_depth0_clean_ltr.tsv"); done' in text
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
TOOL_PREFIXES = ("$PRINTE", "$LTR_PEEL", "$KMER2LTR", "$APPTAINER", "printe", "curl")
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
    # The README links it from its goal table (Ancestor -> present, before Install), not as
    # the first stop: it runs on a Linux server only. The guide links it near its top.
    readme = (ROOT / "README.md").read_text()
    goals = readme.split("## What do you want to do?", 1)[1].split("\n## ", 1)[0]
    row = next(line for line in goals.splitlines() if "track1-past-to-present.md" in line)
    assert "(examples/arabidopsis/)" in row, "the Ancestor -> present row does not link the tutorial"
    assert "Linux" in row, "the Ancestor -> present row does not say it runs on Linux"
    guide = ROOT / "docs" / "track1-past-to-present.md"
    top = "\n".join(guide.read_text().splitlines()[:20])
    assert "(../examples/arabidopsis/)" in top, "track1 guide: no link to the tutorial near the top"
    assert (ROOT / "examples" / "arabidopsis").is_dir()


def test_readme_opens_with_the_headline_figure():
    opening = README.read_text().split("\n## ", 1)[0]
    m = re.search(r"!\[[^\]]*\]\((img/fit\.png)\)", opening)
    assert m, "the opening (before the first '## ' heading) does not show img/fit.png"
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


# ---- step 00 with a stand-in apptainer and curl: an image that is published is pulled,
# PrinTE's image that is not yet published is built from the checkout, and every other
# failure says why in plain words

STEP00_APPTAINER = """#!/usr/bin/env bash
echo "$*" >> "$CALLS"
case $1 in
  pull)  [[ -n ${PULL_FAILS:-} ]] && { echo "FATAL:   $PULL_FAILS" >&2; exit 255; }
         echo image > "$3" ;;
  build) [[ -n ${BUILD_FAILS:-} ]] && { echo "FATAL:   $BUILD_FAILS" >&2; exit 255; }
         [[ -n ${NO_NEWUIDMAP:-} && $* != *--ignore-subuid* ]] &&
           { echo "FATAL:   newuidmap was not found in PATH" >&2; exit 255; }
         echo "WARNING: 'nodev' mount option set on /tmp" >&2
         echo "built in $PWD from ${*: -1}" >> "$CALLS"; echo image > "${*: -2:1}" ;;
  exec)  echo "PrinTE 9.9.9" ;;
  inspect) echo "org.opencontainers.image.revision abc123" ;;
esac
"""
# A registry that holds every image unless MISSING names it, or that cannot be reached.
STEP00_CURL = """#!/usr/bin/env bash
[[ -n ${OFFLINE:-} ]] && exit 6
url=${*: -1}
case $url in
  *token*) echo '{"token":"t"}' ;;
  *) if [[ -n ${MISSING:-} && $url == *"$MISSING"* ]]; then echo 404; else echo 200; fi ;;
esac
"""


def _step00(tmp_path, in_checkout=True, version="1.0.4", **extra):
    """Run step 00 on a fresh copy of the tutorial, inside a stand-in checkout of PrinTE
    VERSION, or on its own. Returns (result, tutorial folder, apptainer calls)."""
    root = tmp_path / "PrinTE"
    ex = root / "examples" / "arabidopsis"
    shutil.copytree(EX, ex, ignore=shutil.ignore_patterns("work", "*.sif", "full_results"))
    if in_checkout:
        (root / "containers").mkdir()
        (root / "containers" / "printe.def").write_text("Bootstrap: docker\n")
        (root / "src" / "printe").mkdir(parents=True)
        (root / "src" / "printe" / "__init__.py").write_text(f'__version__ = "{version}"\n')
    bindir = tmp_path / "fakebin"
    bindir.mkdir()
    for name, body in (("apptainer", STEP00_APPTAINER), ("curl", STEP00_CURL)):
        (bindir / name).write_text(body)
        (bindir / name).chmod(0o755)
    calls = tmp_path / "calls"
    calls.touch()
    env = {"PATH": f"{bindir}:/usr/bin:/bin", "HOME": os.environ.get("HOME", "/tmp"),
           "CALLS": str(calls), **extra}
    r = subprocess.run(["bash", str(ex / "steps" / "00_get_tools.sh")], capture_output=True,
                       text=True, env=env)
    # Each step sends everything to its log and the terminal, both on stdout.
    return r.returncode, r.stdout + r.stderr, ex, calls.read_text()


def _printe_tag():
    return re.search(r"^PRINTE_IMAGE=\S+:(\S+)$", (EX / "config.sh").read_text(), re.M).group(1)


@linux_only
def test_step00_pulls_published_images(tmp_path):
    rc, out, ex, calls = _step00(tmp_path)
    assert rc == 0, out
    assert calls.count("pull --force") == 2 and "build" not in calls
    assert (ex / "printe.sif").exists() and (ex / "ltr_peel.sif").exists()
    assert "LTR_peel commit: abc123" in out


@linux_only
def test_step00_builds_printe_from_the_checkout_when_its_image_is_unpublished(tmp_path):
    rc, out, ex, calls = _step00(tmp_path, version=_printe_tag(), MISSING="printe/manifests")
    assert rc == 0, out
    assert "has no published image yet" in out
    assert f"built in {tmp_path / 'PrinTE'} from containers/printe.def" in calls
    assert calls.count("pull --force") == 1, "only LTR_peel's image should be pulled"
    assert "FATAL" not in out
    assert (ex / "printe.sif").exists()
    # the build's chatter, warnings included, goes only to the step's log
    assert "nodev" not in out and "nodev" in (ex / "work" / "logs" / "00.log").read_text()
    assert "tail -f work/logs/00.log" in out


@linux_only
@pytest.mark.parametrize("in_checkout, version", [(False, None), (True, "0.0.1")])
def test_step00_explains_an_unpublished_image_it_cannot_build(tmp_path, in_checkout, version):
    rc, out, ex, calls = _step00(tmp_path, in_checkout=in_checkout, version=version,
                           MISSING="printe/manifests")
    assert rc == 1
    assert "is not published" in out and "not a" in out and "PRINTE_SIF=" in out
    assert "pull" not in calls and "build" not in calls
    assert not (ex / "printe.sif").exists()


@linux_only
def test_step00_points_to_the_login_node_when_the_registry_is_unreachable(tmp_path):
    rc, out, ex, _ = _step00(tmp_path, OFFLINE="1", PULL_FAILS="dial tcp: lookup ghcr.io: no such host")
    assert rc == 1
    assert "could not reach ghcr.io" in out and "--until 00" in out
    assert not (ex / "printe.sif").exists()


@linux_only
def test_step00_names_the_cache_folders_when_the_disk_fills(tmp_path):
    rc, out, ex, _ = _step00(tmp_path, PULL_FAILS="write /home/u/.apptainer/cache/x: disk quota exceeded")
    assert rc == 1
    assert "disk filled up" in out and "APPTAINER_CACHEDIR" in out


@linux_only
def test_step00_explains_a_failed_build(tmp_path):
    rc, out, _, _ = _step00(tmp_path, version=_printe_tag(), MISSING="printe/manifests",
                      BUILD_FAILS="while running %post section: exit status 1")
    assert rc == 1
    assert "stopped while building PrinTE's image" in out and "issues" in out
    assert "while running %post section" in out    # the end of the build's output is shown


@linux_only
def test_step00_retries_the_build_without_subuid_when_newuidmap_is_missing(tmp_path):
    rc, out, ex, calls = _step00(tmp_path, version=_printe_tag(), MISSING="printe/manifests",
                                 NO_NEWUIDMAP="1")
    assert rc == 0, out
    assert "--ignore-subuid" in calls and (ex / "printe.sif").exists()
