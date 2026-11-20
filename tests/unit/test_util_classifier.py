"""Every utility that counts intact LTR-RTs or solos agrees with printe.te_classify
on one fixture with nesting, a solo, a fragment, a gene hit and same-named Helitrons."""

import os
import subprocess
import sys
from pathlib import Path

import pytest

from printe import te_classify as tc

SRC = str(Path(__file__).resolve().parents[2] / "src")

GYP = "Hh#LTR/Gypsy~LTRlen:30"
LN = "Ln#LTR/Copia~LTRlen:20"
HEL = "TE_00016449#DNA/Helitron"
TWIN = "Tw#LTR/Copia~LTRlen:20"
HAT = "Hs#DNA/hAT"
IG = "Ig#LTR/Gypsy~LTRlen:25"


def host_with(chrom, at, host, tsd, nested, nested_tsd="NA"):
    """A host cut by `nested`, named as nest_inserter names them."""
    return [
        (chrom, at, at + 50, f"{host};CUT_BY:{nested}", tsd),
        (chrom, at + 50, at + 90, f"{nested};NESTED_IN:{host}", nested_tsd),
        (chrom, at + 90, at + 150, f"{host};CUT_BY:{nested}", tsd),
    ]


ROWS = (
    [("chr1", 0, 100, "gene1", "NA")]
    + host_with("chr1", 200, "gene2", "NA", IG, "CCGGA")            # a gene hit by an LTR-RT
    + host_with("chr1", 400, GYP, "GATTA", LN, "TTCAG")             # host split by a nested intact LTR-RT
    + [("chr1", 600, 650, "So#LTR/Copia~LTRlen:20_SOLO", "ACGTA"),
       ("chr1", 700, 750, "Fr_FRAG#LTR/Gypsy~LTRlen:30", "AAAAA"),
       ("chr1", 800, 1000, "A#LTR/Gypsy~LTRlen:30", "CCCCC")]
    + host_with("chr1", 1100, HAT, "ACGTA", HEL)                    # complete same-named Helitrons, TSD NA
    + host_with("chr1", 1300, HAT, "TTGCA", HEL)
    + [("chr1", 2100, 2150, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "CCCCC"),      # a nested TE that a later TE cut
       ("chr1", 2150, 2170, "X#DNA/DTC;NESTED_IN:Y#DNA/DTA;CUT_BY:W#DNA/DTD", "GGGGG"),
       ("chr1", 2170, 2230, "W#DNA/DTD;NESTED_IN:X#DNA/DTC;NESTED_IN:Y#DNA/DTA", "TATAT"),
       ("chr1", 2230, 2290, "X#DNA/DTC;NESTED_IN:Y#DNA/DTA;CUT_BY:W#DNA/DTD", "GGGGG"),
       ("chr1", 2290, 2350, "Y#DNA/DTA;CUT_BY:X#DNA/DTC", "CCCCC")]
    + host_with("chr2", 100, HAT, "GGATC", TWIN)                    # same-named complete LTR-RTs, TSD NA
    + host_with("chr2", 300, HAT, "CATGC", TWIN)
)
N_INTACT_LTR, N_SOLO = 5, 1   # Ig, Ln, A, and the two Tw copies; So


def write_fixture(tmp_path):
    bed = tmp_path / "gen10_final.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\t{n}\t{t}\t+\n" for c, s, e, n, t in ROWS))
    fa = tmp_path / "gen10_final.fasta"
    fa.write_text(">chr1\n" + "ACGT" * 500 + "\n>chr2\n" + "ACGT" * 150 + "\n")
    return bed, fa


def run(module, *args, cwd):
    return subprocess.run([sys.executable, "-m", f"printe.{module}", *map(str, args)], cwd=cwd,
                          capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=SRC))


def test_fixture_counts_in_the_classifier(tmp_path):
    bed, _ = write_fixture(tmp_path)
    feats = tc.read_bed(bed)
    s = tc.survey(feats)
    ltr = [f for f in feats if f.category is tc.Category.INTACT and f.parsed.family[0] == "LTR"]
    assert len(ltr) == N_INTACT_LTR and s.n_solo == N_SOLO


def test_solo_intact_count(tmp_path):
    bed, _ = write_fixture(tmp_path)
    p = run("util.solo_intact_count", bed, "-o", "c.tsv", cwd=tmp_path)
    assert p.returncode == 0, p.stderr
    row = (tmp_path / "c.tsv").read_text().splitlines()[1].split("\t")
    assert (int(row[3]), int(row[2])) == (N_INTACT_LTR, N_SOLO)


def test_stats_report(tmp_path):
    bed, _ = write_fixture(tmp_path)
    p = run("util.stats_report", "--bed", bed, "--out_prefix", "st", cwd=tmp_path)
    assert p.returncode == 0, p.stderr
    intact = [x.split("\t") for x in (tmp_path / "st_intact.tsv").read_text().splitlines()[1:]]
    assert sum(int(r[1]) for r in intact if r[0].startswith("LTR/")) == N_INTACT_LTR
    overall = dict(x.split("\t")[:2] for x in (tmp_path / "st_overall.tsv").read_text().splitlines()[1:])
    assert int(overall["SoloLTR"]) == N_SOLO


def test_plot_solo_intact(tmp_path):
    from printe.util import plot_solo_intact
    bed, _ = write_fixture(tmp_path)
    counts, _ = plot_solo_intact.process_bed_file(str(bed))
    assert (counts["Intact TE"], counts["SoloLTR"]) == (N_INTACT_LTR, N_SOLO)


def test_plot_te_frac_splits_bp_like_the_classifier(tmp_path):
    from printe.util import plot_TE_frac
    bed, _ = write_fixture(tmp_path)
    feats = tc.classify(tc.read_bed(bed))
    bp = {c: sum(f.length for f in feats if f.category is c) for c in tc.Category}
    lengths = plot_TE_frac.process_bed_file(str(bed))
    assert lengths["Intact TE"] == bp[tc.Category.INTACT]
    assert lengths["Fragmented TE"] == bp[tc.Category.FRAGMENT]
    assert lengths["SoloLTR"] == bp[tc.Category.SOLO]
    assert lengths["Intact gene"] == bp[tc.Category.GENE]


def test_benchmark_printe_intact(tmp_path):
    bed, _ = write_fixture(tmp_path)
    pas = tmp_path / "calls.pass.list"
    pas.write_text("chr1:601..650\nchr1:801..1000\n")   # the solo So, and the intact A (1-based)
    p = run("util.bedtools", "-pass_scn", pas, "-bed", bed, "--printe-intact", "-r", "0.5",
            cwd=tmp_path)
    assert f"{N_INTACT_LTR} intact LTR-RT entries" in p.stdout, p.stdout + p.stderr
    # The truth is the intact LTR-RTs only: A is the one hit, and the call on the solo has no
    # truth feature to match, so it is a false positive.
    assert "Overlapping entries: 1 (1 unique)" in p.stdout
    assert f"Entries unique to SCN/PASS file: {N_SOLO}" in p.stdout
    assert f"truths {N_INTACT_LTR})" in p.stdout
    # Without the flag the solo is a truth feature, and its call is a hit.
    q = run("util.bedtools", "-pass_scn", pas, "-bed", bed, "-r", "0.5", cwd=tmp_path)
    assert "Overlapping entries: 2 (2 unique)" in q.stdout, q.stdout + q.stderr


def test_plot_bed_fa_density_counts_like_the_classifier(tmp_path):
    from printe.util import plot_bed_fa_density
    bed, _ = write_fixture(tmp_path)
    label = {tc.Category.GENE: "Intact gene", tc.Category.GENE_DISRUPTED: "Fragmented gene",
             tc.Category.INTACT: "Intact TE", tc.Category.SOLO: "SoloLTR",
             tc.Category.FRAGMENT: "Fragmented TE"}
    feats = tc.classify(tc.read_bed(bed))
    df = plot_bed_fa_density.parse_bed_with_category(str(bed))
    assert sorted(zip(df["length"], df["category"])) == sorted(
        (f.length, label[f.category]) for f in feats)


@pytest.mark.parametrize("eids", [True, False], ids=["eid_bed", "legacy_bed"])
def test_plot_bed_fa_density_reads_te_names_and_whole_helitrons_exactly(tmp_path, eids):
    """A TE whose name starts with "gene" is a TE (its name has a '#'); two complete Helitrons
    of one name, both with TSD NA, are two intact TEs, not the pieces of one."""
    from printe.util import plot_bed_fa_density
    rows = [("c1", 0, 100, "gene1", "NA"), ("c1", 200, 300, "geneX#LTR/Copia~LTRlen:20", "ACGTA"),
            ("c1", 400, 500, "Hel1#DC/Helitron;NESTED_IN:gene9", "NA"),
            ("c1", 600, 750, "Hel1#DC/Helitron;NESTED_IN:gene9", "NA")]
    bed = tmp_path / "t.bed"
    bed.write_text("".join(f"{c}\t{s}\t{e}\t{n}\t{t}\t+" + (f"\te0.{k}" if eids else "") + "\n"
                           for k, (c, s, e, n, t) in enumerate(rows)))
    df = plot_bed_fa_density.parse_bed_with_category(str(bed))
    assert list(zip(df["length"], df["category"])) == [
        (100, "Intact gene"), (100, "Intact TE"), (100, "Intact TE"), (150, "Intact TE")]
    p = run("util.plot_bed_fa_density", bed, "density.pdf", cwd=tmp_path)
    assert p.returncode == 0, p.stderr
    assert (tmp_path / "density.pdf").stat().st_size > 0


def test_extract_intact_ltr(tmp_path):
    from printe import extract_intact_LTR
    bed, _ = write_fixture(tmp_path)
    assert len(extract_intact_LTR.intact_ltr_features(str(bed))) == N_INTACT_LTR


def test_generation_is_the_gen_prefix_or_zero():
    from printe.util import plot_solo_intact, plot_TE_frac, solo_intact_count
    for name, gen in [("gen250_final.bed", 250), ("burnin.bed", 0), ("burnin_gen5_final.bed", 0),
                      ("gen7_burnin.bed", 7), ("/x/gen30_final.bed", 30)]:
        assert solo_intact_count.extract_generation(name) == gen
        assert plot_solo_intact.extract_generation(name) == gen
        assert plot_TE_frac.extract_gen_number(os.path.basename(name)) == gen


def test_a_malformed_row_stops_the_tools_with_file_and_line(tmp_path):
    bed = tmp_path / "bad.bed"
    bed.write_text("chr1\t0\t100\tgene1\tNA\t+\nchr1\tx\t100\tgene2\tNA\t+\n")
    for module, args in [("util.solo_intact_count", [bed]),
                         ("util.stats_report", ["--bed", bed, "--out_prefix", "o"]),
                         ("util.plot_solo_intact", ["--bed", bed, "--out_prefix", "o"]),
                         ("util.plot_bed_fa_density", [bed, "o.pdf"])]:
        p = run(module, *args, cwd=tmp_path)
        assert p.returncode != 0 and "bad.bed:2" in p.stderr, (module, p.stderr)
