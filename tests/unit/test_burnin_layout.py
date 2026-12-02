"""Burn-in (printe.synthetic_genome + printe.shared_ltr_inserter): composition and layout."""

import random
import re
from collections import Counter

import pytest

from tests.unit.insert_helpers import (
    check_burnin_eids,
    fasta_names,
    random_seq,
    read_fasta,
    read_rows,
    revcomp,
    run_module,
    write_fasta,
)

FAMILIES = {  # superfamily: (count, length, ltr_len, weight)
    "LTR/Gypsy": (4, 10000, 600, 0.3),
    "LTR/Copia": (4, 4000, 300, 0.2),
    "DNA/Helitron": (4, 1500, None, 0.3),
    "MITE/DTA": (4, 300, None, 0.2),
}


def long_te_library(path, rnd):
    lib = {}
    for fam, (n, length, ltr, _w) in FAMILIES.items():
        for i in range(n):
            name = f"{fam.split('/')[1][:3]}{i}#{fam}" + (f"~LTRlen:{ltr}" if ltr else "")
            if ltr:
                end = random_seq(ltr, rnd)
                lib[name] = end + random_seq(length - 2 * ltr, rnd) + end
            else:
                lib[name] = random_seq(length, rnd)
    write_fasta(path, lib)
    return lib


def ratios_file(path, families=FAMILIES, extra=""):
    path.write_text("# class\tsuperfamily\tintact\tfrag\ttransposition\n"
                    + "".join(f"{f.split('/')[0]}\t{f.split('/')[1]}\t{v[3]}\t{v[3]}\tcopypaste\n"
                              for f, v in families.items()) + extra)
    return path


def burnin(d, cds_percent, size, seed, *targets, m=1, chroms=2, lib="lib.fa", ratios="r.tsv",
           mmax=5, check=True):
    """synthetic_genome then shared_ltr_inserter, as PrinTE.sh runs them."""
    run_module("printe.synthetic_genome", d, "-cds", "cds.fa", "-out_prefix", "backbone",
               "-chr_number", chroms, "-size", size, "-seed", seed, "-cds_percent", cds_percent)
    return run_module("printe.shared_ltr_inserter", d, "-genome", "backbone.fa", "-TE", lib,
                      *targets, "-TsTv", 1, "-bed", "backbone.bed", "-output", "burnin",
                      "-seed", seed, "-TE_ratio", ratios, "-stat_out", "burnin.stat",
                      "-k", 10, "-Mmax", mmax, "-pdf_out", "mut.pdf", "-m", m, check=check)


@pytest.fixture
def world(tmp_path):
    rnd = random.Random(21)
    write_fasta(tmp_path / "cds.fa", {f"cds{i}": "ATG" + random_seq(294, rnd) + "TAA"
                                      for i in range(400)})
    lib = long_te_library(tmp_path / "lib.fa", rnd)
    ratios_file(tmp_path / "r.tsv")
    return tmp_path, lib


def family_of(name):
    return re.search(r"#([^/]+/[^/~;_]+)", name).group(1)


def chi2_ok(counts, weights, df_min=1):
    """Pearson chi-square of counts against weights; True when p > 0.001."""
    n = sum(counts.values())
    total = sum(weights.values())
    stat = sum((counts.get(f, 0) - n * w / total) ** 2 / (n * w / total) for f, w in weights.items())
    df = max(df_min, len(weights) - 1)
    # p > 0.001 critical values of chi-square
    return stat < {1: 10.83, 2: 13.82, 3: 16.27, 4: 18.47, 5: 20.52}[df], stat


@pytest.mark.parametrize("cds_percent,size", [(4, "1Mb"), (25, "400kb")])
def test_burnin_composition_follows_the_weights_with_long_tes(world, cds_percent, size):
    d, _ = world
    intact, frag = Counter(), Counter()
    for seed in (1, 2, 3, 4):
        burnin(d, cds_percent, size, seed, "-n_intact", 30, "-p_frag", 8)
        for r in read_rows(d / "burnin.bed"):
            if "#" in r["name"]:
                (frag if "_FRAG" in r["name"] else intact)[family_of(r["name"])] += 1
    weights = {f: v[3] for f, v in FAMILIES.items()}
    assert sum(intact.values()) == 120
    assert sum(frag.values()) > 60
    ok_i, s_i = chi2_ok(intact, weights)
    ok_f, s_f = chi2_ok(frag, weights)
    assert ok_i and ok_f, (dict(intact), s_i, dict(frag), s_f)


def test_burnin_keeps_genes_whole_spacing_and_tsds(world):
    d, lib = world
    burnin(d, 25, "400kb", 5, "-p_intact", 20, "-p_frag", 10, mmax=0)
    g = read_fasta(d / "burnin.fasta")
    cds = read_fasta(d / "backbone.cds")
    rows = read_rows(d / "burnin.bed")
    by = {}
    for r in rows:
        by.setdefault(r["chrom"], []).append(r)
        assert ";" not in r["name"]
        seq = g[r["chrom"]][r["start"]:r["end"]]
        if "#" not in r["name"]:
            assert seq == cds[r["name"]], r["name"]
            continue
        t = 0 if r["tsd"] == "NA" else len(r["tsd"])
        if t:
            assert g[r["chrom"]][r["start"] - t:r["start"]] == r["tsd"]
            assert g[r["chrom"]][r["end"]:r["end"] + t] == r["tsd"]
        if "_FRAG" not in r["name"]:
            want = lib[r["name"]]
            assert seq == (want if r["strand"] == "+" else revcomp(want)), r["name"]
    assert sorted(cds) == sorted(r["name"] for r in rows if "#" not in r["name"])
    for rs in by.values():
        rs.sort(key=lambda r: r["start"])
        for a, b in zip(rs, rs[1:]):
            gap = b["start"] - a["end"]
            assert gap >= 20, (a["name"], b["name"], gap)
    size = sum(len(s) for s in g.values())
    backbone = sum(len(s) for s in read_fasta(d / "backbone.fa").values())
    assert size == backbone


def test_burnin_stat_reports_requested_and_achieved_composition(world):
    d, _ = world
    burnin(d, 25, "400kb", 6, "-p_intact", 20, "-p_frag", 10)
    stat = (d / "burnin.stat").read_text()
    first = stat.splitlines()[0]
    assert re.search(r"(\d+) TEs", first)
    assert re.search(r"^Requested: INTACT 20\.00% of genome, FRAG 10\.00% of genome \(reached\)$", stat, re.M)
    table = stat.split("\nclass\tsuperfamily\t")[1].splitlines()[1:]
    got = {"/".join(ln.split("\t")[:2]): ln.split("\t")[2:] for ln in table}
    assert set(got) == set(FAMILIES)
    rows = read_rows(d / "burnin.bed")
    n = Counter(family_of(r["name"]) for r in rows if "#" in r["name"] and "_FRAG" not in r["name"])
    for fam, cols in got.items():
        assert float(cols[0]) == pytest.approx(FAMILIES[fam][3], abs=1e-4)
        assert int(cols[2]) == n[fam]
        assert float(cols[1]) == pytest.approx(n[fam] / sum(n.values()), abs=1e-4)
    pct = float(stat.split("TE bp inserted=")[1].split("(")[1].split("%")[0])
    assert 19.5 < pct < 27


def test_an_unreachable_target_warns_and_reports_what_was_reached(world):
    d, _ = world
    p = burnin(d, 25, "400kb", 7, "-p_intact", 50, "-p_frag", 40)
    out = p.stdout + p.stderr
    assert re.search(r"(?i)warning: .*not reached", out), out[-1500:]
    stat = (d / "burnin.stat").read_text()
    m = re.search(r"^Requested: INTACT 50\.00% of genome, FRAG 40\.00% of genome \(not reached", stat, re.M)
    assert m, stat
    achieved = float(stat.split("TE bp inserted=")[1].split("(")[1].split("%")[0])
    assert achieved < 50


def test_a_ratios_family_missing_from_the_library_warns_and_is_renormalized(world):
    d, _ = world
    ratios_file(d / "r2.tsv", extra="LTR\tTy3\t0.5\t0.5\tcopypaste\n")
    p = burnin(d, 4, "1Mb", 8, "-n_intact", 60, ratios="r2.tsv")
    warn = [ln for ln in (p.stdout + p.stderr).splitlines() if "LTR/Ty3" in ln]
    assert len(warn) == 1 and "warning" in warn[0].lower(), warn
    stat = (d / "burnin.stat").read_text()
    assert "LTR\tTy3" not in stat
    got = {"/".join(ln.split("\t")[:2]): float(ln.split("\t")[2])
           for ln in stat.split("\nclass\tsuperfamily\t")[1].splitlines()[1:]}
    assert got == pytest.approx({f: v[3] for f, v in FAMILIES.items()}, abs=1e-4)


def test_unknown_tir_tsds_span_2_to_10(tmp_path):
    rnd = random.Random(3)
    write_fasta(tmp_path / "cds.fa", {f"cds{i}": random_seq(300, rnd) for i in range(50)})
    write_fasta(tmp_path / "lib.fa", {f"U{i}#DNA/unknown": random_seq(150, rnd) for i in range(5)})
    (tmp_path / "r.tsv").write_text("DNA\tunknown\t1\t1\tcutpaste\n")
    burnin(tmp_path, 5, "300kb", 4, "-n_intact", 120, chroms=1)
    lens = Counter(len(r["tsd"]) for r in read_rows(tmp_path / "burnin.bed") if "#" in r["name"])
    assert set(lens) <= set(range(2, 11)) and len(lens) >= 7, lens


def test_minus_strand_tes_complement_iupac_codes(tmp_path):
    rnd = random.Random(4)
    write_fasta(tmp_path / "cds.fa", {f"cds{i}": random_seq(300, rnd) for i in range(50)})
    te = random_seq(200, rnd, "ACGTRYKMSWBDHVN")
    write_fasta(tmp_path / "lib.fa", {"Odd1#DNA/Helitron": te})
    (tmp_path / "r.tsv").write_text("DNA\tHelitron\t1\t1\n")
    burnin(tmp_path, 5, "300kb", 4, "-n_intact", 30, chroms=1, mmax=0)
    g = read_fasta(tmp_path / "burnin.fasta")["chr1"]
    rows = [r for r in read_rows(tmp_path / "burnin.bed") if "#" in r["name"]]
    assert {r["strand"] for r in rows} == {"+", "-"}
    for r in rows:
        assert g[r["start"]:r["end"]] == (te if r["strand"] == "+" else revcomp(te))


def test_same_burnin_for_any_m_hash_seed_and_backbone_record_order(world):
    d, _ = world
    burnin(d, 4, "1Mb", 9, "-n_intact", 30, "-p_frag", 5, m=1, chroms=3)
    ref = (read_fasta(d / "burnin.fasta"), (d / "burnin.bed").read_text(), (d / "burnin.stat").read_text())
    order = fasta_names(d / "backbone.fa")
    bb = read_fasta(d / "backbone.fa")
    for m, names, hs in ((2, order, "0"), (3, order[::-1], "1")):
        write_fasta(d / "backbone.fa", [(c, bb[c]) for c in names])
        run_module("printe.shared_ltr_inserter", d, "-genome", "backbone.fa", "-TE", "lib.fa",
                   "-n_intact", 30, "-p_frag", 5, "-TsTv", 1, "-bed", "backbone.bed", "-output",
                   "burnin", "-seed", 9, "-TE_ratio", "r.tsv", "-stat_out", "burnin.stat", "-k", 10,
                   "-Mmax", 5, "-pdf_out", "mut.pdf", "-m", m, env={"PYTHONHASHSEED": hs})
        assert fasta_names(d / "burnin.fasta") == names
        got = (read_fasta(d / "burnin.fasta"), (d / "burnin.bed").read_text(), (d / "burnin.stat").read_text())
        assert got == ref


def test_backbone_is_unchanged_and_reports_its_cds_share(tmp_path):
    rnd = random.Random(5)
    write_fasta(tmp_path / "cds.fa", {f"cds{i}": random_seq(300, rnd) for i in range(40)})
    p = run_module("printe.synthetic_genome", tmp_path, "-cds", "cds.fa", "-out_prefix", "b",
                   "-chr_number", 2, "-size", "60kb", "-seed", 3, "-cds_percent", 10)
    g = read_fasta(tmp_path / "b.fa")
    rows = [ln.split("\t") for ln in (tmp_path / "b.bed").read_text().splitlines()]
    cds_bp = sum(int(r[2]) - int(r[1]) for r in rows)
    pct = float(re.search(r"CDS accounts for ([\d.]+)%", p.stdout).group(1))
    assert pct == pytest.approx(100 * cds_bp / sum(len(s) for s in g.values()), abs=0.01)
    # genes evenly spaced: every inter-gene region on a chromosome differs by at most 1 bp
    for c in g:
        rs = sorted((int(r[1]), int(r[2])) for r in rows if r[0] == c)
        gaps = [rs[0][0]] + [b[0] - a[1] for a, b in zip(rs, rs[1:])] + [len(g[c]) - rs[-1][1]]
        assert max(gaps) - min(gaps) <= 1


def test_burnin_draws_library_records_and_accepts_repeated_names(tmp_path):
    # three records share the name Rep (copies of one element), One has one record: a draw
    # is a record, so Rep is drawn 3 times as often and every Rep copy appears
    rnd = random.Random(6)
    write_fasta(tmp_path / "cds.fa", {f"cds{i}": random_seq(300, rnd) for i in range(50)})
    rep = [random_seq(200, rnd) for _ in range(3)]
    write_fasta(tmp_path / "lib.fa", [("Rep#DNA/Helitron", s) for s in rep]
                + [("One#DNA/Helitron", random_seq(200, rnd))])
    (tmp_path / "r.tsv").write_text("DNA\tHelitron\t1\t1\n")
    burnin(tmp_path, 5, "400kb", 4, "-n_intact", 200, chroms=1, mmax=0)
    g = read_fasta(tmp_path / "burnin.fasta")["chr1"]
    rows = [r for r in read_rows(tmp_path / "burnin.bed") if "#" in r["name"]]
    n = Counter(r["name"] for r in rows)
    assert sum(n.values()) == 200
    assert abs(n["Rep#DNA/Helitron"] - 150) < 4 * (200 * 0.75 * 0.25) ** 0.5, n
    got = {g[r["start"]:r["end"]] if r["strand"] == "+" else revcomp(g[r["start"]:r["end"]])
           for r in rows if r["name"].startswith("Rep")}
    assert got == set(rep)


def _irregular_genes(d, close):
    rnd = random.Random(7)
    write_fasta(d / "g.fa", {"chr1": random_seq(20000, rnd), "chr2": random_seq(3000, rnd)})
    (d / "g.bed").write_text(f"chr1\t100\t400\tgA\nchr1\t{400 + close}\t{700 + close}\tgB\n"
                             "chr1\t15000\t15300\tgC\nchr2\t100\t200\tgD\n")
    lib = {f"E{i}#DNA/Helitron": random_seq(400, rnd) for i in range(5)}
    end = random_seq(500, rnd)
    lib["Huge#LTR/Gypsy~LTRlen:500"] = end + random_seq(4000, rnd) + end
    write_fasta(d / "lib.fa", lib)
    (d / "r.tsv").write_text("DNA\tHelitron\t0.9\t0.9\nLTR\tGypsy\t0.1\t0.1\n")
    return run_module("printe.shared_ltr_inserter", d, "-genome", "g.fa", "-TE", "lib.fa",
                      "-p_intact", 70, "-bed", "g.bed", "-output", "o", "-seed", 3,
                      "-TE_ratio", "r.tsv", "-stat_out", "o.stat", "-Mmax", 0, "-pdf_out", "m.pdf")


@pytest.mark.parametrize("close", [30, 300])
def test_genes_keep_20_bp_between_them_when_the_backbone_shrinks(tmp_path, close):
    p = _irregular_genes(tmp_path, close)
    genes = sorted((r["chrom"], r["start"], r["end"]) for r in read_rows(tmp_path / "o.bed")
                   if "#" not in r["name"])
    gap = [b[1] - a[2] for a, b in zip(genes, genes[1:]) if a[0] == b[0]]
    assert min(gap) >= 20, gap
    assert "closer than" not in p.stdout + p.stderr


def test_genes_given_closer_than_20_bp_stay_as_they_are_with_a_warning(tmp_path):
    p = _irregular_genes(tmp_path, 8)
    genes = sorted((r["chrom"], r["start"], r["end"]) for r in read_rows(tmp_path / "o.bed")
                   if "#" not in r["name"])
    assert genes[1][1] - genes[0][2] == 8
    assert re.search(r"warning: chr1: .*closer than 20 bp", p.stdout + p.stderr)


def test_room_needed_follows_the_spacing_and_the_longest_tsd(monkeypatch):
    from printe import cutpaste_common as cc
    from printe import shared_ltr_inserter as sli

    assert sli.MAX_TSD == max([hi for _lo, hi in cc.TSD_RULES.values()] + [cc.DEFAULT_TSD])
    monkeypatch.setattr(sli, "SPACING", 7)
    unit = 2 * 7 + sli.MAX_TSD
    assert sli.room_needed(3, 4, 30) == unit * 3 + sli.MAX_TSD + unit * 4 + 30


def test_the_stat_names_why_a_target_was_not_reached(tmp_path, monkeypatch, capsys):
    from printe import shared_ltr_inserter as sli

    rnd = random.Random(8)
    write_fasta(tmp_path / "g.fa", {"chr1": random_seq(5000, rnd)})
    (tmp_path / "g.bed").write_text("chr1\t100\t400\tg1\n")
    write_fasta(tmp_path / "lib.fa", {"Tiny#DNA/Helitron": "A"})
    monkeypatch.setattr(sli, "MAX_EMPTY_FRAGMENTS", 0)
    monkeypatch.chdir(tmp_path)
    sli.main(["-genome", "g.fa", "-TE", "lib.fa", "-p_frag", "10", "-bed", "g.bed", "-output", "o",
              "-seed", "1", "-stat_out", "o.stat", "-Mmax", "0", "-pdf_out", "m.pdf"])
    line = next(ln for ln in (tmp_path / "o.stat").read_text().splitlines() if ln.startswith("Requested"))
    assert "not reached" in line and "fragments" in line and "backbone" not in line, line


def test_burnin_writes_element_ids_in_coordinate_order(world):
    d, _ = world
    burnin(d, 25, "400kb", 10, "-p_intact", 20, "-p_frag", 10, chroms=2)
    assert check_burnin_eids(d / "burnin.bed") == []
    rows = read_rows(d / "burnin.bed")
    assert any("#" not in r["name"] for r in rows) and any("_FRAG" in r["name"] for r in rows)


def _stress_world(d):
    """Genes at the chromosome ends, touching, overlapping and 1..41 bp apart; long TEs."""
    rnd = random.Random(31)
    g = {"chrB": random_seq(60000, rnd), "chrA": random_seq(9000, rnd)}
    genes, at = [], 0
    for gap in (1, 5, 15, 19, 20, 21, 25, 39, 40, 41, 0, -50, 300, 3000):
        genes.append(("chrB", at, at + 200))
        at += 200 + gap
    genes += [("chrB", at, at + 200), ("chrB", 59850, 60000),
              ("chrA", 0, 100), ("chrA", 110, 200), ("chrA", 8900, 9000)]
    genes = sorted(set(genes))
    write_fasta(d / "g.fa", g)
    (d / "g.bed").write_text("".join(f"{c}\t{s}\t{e}\tgene{i}\n" for i, (c, s, e) in enumerate(genes)))
    lib = []
    end = random_seq(800, rnd)
    lib.append(("Big#LTR/Gypsy~LTRlen:800", end + random_seq(8400, rnd) + end))
    end = random_seq(300, rnd)
    lib.append(("Mid#LTR/Copia~LTRlen:300", end + random_seq(3400, rnd) + end))
    lib += [("Lin#LINE/L1", random_seq(2000, rnd)), ("Lin#LINE/L1", random_seq(1500, rnd)),
            ("Hel#DNA/Helitron", random_seq(400, rnd)), ("Odd#Weird/Thing", random_seq(200, rnd))]
    write_fasta(d / "lib.fa", lib)
    (d / "r.tsv").write_text("LTR\tGypsy\t0.3\t0.3\nLTR\tCopia\t0.2\t0.2\nLINE\tL1\t0.2\t0.2\n"
                             "DNA\tHelitron\t0.2\t0.2\nWeird\tThing\t0.1\t0.1\n")
    return g, {f"gene{i}": x for i, x in enumerate(genes)}


@pytest.mark.parametrize("targets", [("-p_intact", 60, "-p_frag", 30), ("-p_intact", 90),
                                     ("-n_intact", 40, "-p_frag", 50)])
def test_burnin_places_long_tes_between_irregular_genes_up_to_the_room_limit(tmp_path, targets):
    g, genes = _stress_world(tmp_path)
    for seed, m in ((1, 1), (1, 2), (2, 1)):
        run_module("printe.shared_ltr_inserter", tmp_path, "-genome", "g.fa", "-TE", "lib.fa", *targets,
                   "-bed", "g.bed", "-output", f"o{seed}m{m}", "-seed", seed, "-TE_ratio", "r.tsv",
                   "-stat_out", f"o{seed}m{m}.stat", "-Mmax", 0, "-pdf_out", "m.pdf", "-m", m)
    assert (tmp_path / "o1m1.fasta").read_bytes() == (tmp_path / "o1m2.fasta").read_bytes()
    assert (tmp_path / "o1m1.bed").read_bytes() == (tmp_path / "o1m2.bed").read_bytes()
    for seed in (1, 2):
        out = read_fasta(tmp_path / f"o{seed}m1.fasta")
        assert {c: len(s) for c, s in out.items()} == {c: len(s) for c, s in g.items()}
        assert check_burnin_eids(tmp_path / f"o{seed}m1.bed") == []
        by = {}
        for r in read_rows(tmp_path / f"o{seed}m1.bed"):
            by.setdefault(r["chrom"], []).append(r)
            if "#" not in r["name"]:
                c, s, e = genes[r["name"]]
                assert out[r["chrom"]][r["start"]:r["end"]] == g[c][s:e], r["name"]
        for rows in by.values():
            rows.sort(key=lambda r: (r["start"], r["end"]))
            for a, b in zip(rows, rows[1:]):
                gap = b["start"] - a["end"]
                if "#" not in a["name"] and "#" not in b["name"]:
                    given = genes[b["name"]][1] - genes[a["name"]][2]
                    assert gap == given if given < 20 else gap >= 20, (a["name"], b["name"], given, gap)
                else:
                    ta = len(a["tsd"]) if "#" in a["name"] and a["tsd"] != "NA" else 0
                    tb = len(b["tsd"]) if "#" in b["name"] and b["tsd"] != "NA" else 0
                    assert gap >= 20 + ta + tb, (a["name"], b["name"], gap, ta, tb)


@pytest.mark.parametrize("which", ["-genome", "-TE", "-bed"])
def test_unreadable_burnin_inputs_give_a_one_line_error(tmp_path, which):
    _stress_world(tmp_path)
    (tmp_path / "adir").mkdir()
    args = {"-genome": "g.fa", "-TE": "lib.fa", "-bed": "g.bed"}
    args[which] = "adir"
    p = run_module("printe.shared_ltr_inserter", tmp_path, *[x for kv in args.items() for x in kv],
                   "-n_intact", 3, "-output", "o", "-seed", 1, "-Mmax", 0, check=False)
    assert p.returncode != 0
    lines = [ln for ln in p.stderr.splitlines() if ln.strip()]
    named = {"-genome": "-genome adir", "-TE": "-TE adir", "-bed": "gene BED adir"}[which]
    assert len(lines) == 1 and named in lines[0] and "Traceback" not in p.stderr, p.stderr


# ---- inputs that used to give a wrong burn-in, or an error that named no option --------

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def backbone(d, cds, *extra, size="100kb", chroms=1):
    return run_module("printe.synthetic_genome", d, "-cds", cds, "-out_prefix", "b",
                      "-chr_number", chroms, "-size", size, "-seed", 1, *extra, check=False)


def test_a_protein_fasta_given_as_cds_is_refused(tmp_path):
    rnd = random.Random(8)
    write_fasta(tmp_path / "pep.fa", {f"AT1G{i:05d}.1": "M" + random_seq(299, rnd, AMINO_ACIDS)
                                      for i in range(40)})
    p = backbone(tmp_path, "pep.fa", "-cds_percent", 4)
    assert p.returncode != 0
    assert p.stderr.startswith("Error: -c needs coding DNA (CDS), not protein"), p.stderr
    assert "pep.fa" in p.stderr and "TAIR10.cds.fa.gz" in p.stderr, p.stderr
    assert p.stderr.count("\n") == 1, p.stderr
    assert not (tmp_path / "b.fa").exists()


def test_cds_with_lowercase_and_a_few_ambiguity_codes_is_accepted(tmp_path):
    rnd = random.Random(9)
    seqs = {f"cds{i}": random_seq(290, rnd).lower() + "NNRYKMSWNN" for i in range(40)}
    write_fasta(tmp_path / "cds.fa", seqs)
    p = backbone(tmp_path, "cds.fa", "-cds_percent", 4)
    assert p.returncode == 0, p.stderr
    assert p.stderr == ""


@pytest.mark.parametrize("extra, fix", [((), "set -P (e.g. -P 4"), (("-cds_num", 70), "smaller -N")])
def test_cds_that_do_not_fit_say_how_much_and_which_option_to_set(tmp_path, extra, fix):
    # 80 CDS of 1 kb (80 kb) in a 50 kb genome: with neither -P nor -N every CDS is used
    rnd = random.Random(10)
    write_fasta(tmp_path / "cds.fa", {f"cds{i}": random_seq(1000, rnd) for i in range(80)})
    p = backbone(tmp_path, "cds.fa", *extra, size="50kb", chroms=2)
    assert p.returncode != 0
    msg = p.stderr
    assert msg.startswith("Error: ") and msg.count("\n") == 1, msg
    assert ("80 kb" if not extra else "70 kb") in msg and "50 kb genome" in msg, msg
    assert fix in msg and "-sz" in msg, msg
    assert not (tmp_path / "b.fa").exists()


def test_using_all_the_cds_says_so_on_stderr(tmp_path):
    # asked for more genes than the file holds, PrinTE uses them all: a Warning: line, which
    # PrinTE.sh shows on the terminal
    rnd = random.Random(11)
    write_fasta(tmp_path / "cds.fa", {f"cds{i}": random_seq(300, rnd) for i in range(10)})
    for extra in (("-cds_num", 20), ("-cds_percent", 50)):
        p = backbone(tmp_path, "cds.fa", *extra)
        assert p.returncode == 0, p.stderr
        warn = p.stderr.splitlines()
        assert len(warn) == 1 and warn[0].startswith("Warning: ") and "all" in warn[0], p.stderr


def dfam_library(d, lib, rename=(("LTR/Gypsy", "LTR/Ty3"), ("LTR/Copia", "LTR/Ty1"))):
    out = {}
    for name, seq in lib.items():
        for old, new in rename:
            name = name.replace(old, new)
        out[name] = seq
    write_fasta(d / "dfam.fa", out)


def test_library_superfamilies_without_a_ratios_row_warn_with_the_renames(world):
    # newer Dfam names the LTR-RTs Ty3 and Ty1: the burn-in would finish with no LTR-RT
    d, lib = world
    dfam_library(d, lib)
    p = burnin(d, 4, "300kb", 8, "-n_intact", 40, lib="dfam.fa")
    warns = [ln for ln in p.stderr.splitlines() if ln.startswith("Warning:")]
    assert len(warns) == 1, p.stderr
    w = warns[0]
    assert "8 of the 16 sequences" in w and "dfam.fa" in w and "r.tsv" in w, w
    assert "LTR/Ty1 (4)" in w and "LTR/Ty3 (4)" in w, w
    assert "rename Ty3 to Gypsy and Ty1 to Copia" in w and "-r" in w, w


def test_a_library_superfamily_the_ratios_leave_out_on_purpose_is_not_a_warning(world):
    # every ratios row has a member: a library superfamily without a row is left out by
    # design (as the bundled library's LTR/Ty3 with the bundled ratios)
    d, lib = world
    lib["Extra1#LTR/Ty3~LTRlen:300"] = lib[next(k for k in lib if "Gypsy" in k)]
    write_fasta(d / "lib2.fa", lib)
    p = burnin(d, 4, "300kb", 8, "-n_intact", 40, lib="lib2.fa")
    assert "Warning:" not in p.stderr, p.stderr


@pytest.mark.parametrize("ratios, said", [
    ("LTR\tGypsy\t1\t1\nLTR\tCopia\t1\t1\n", "none of the 8 sequences"),
    ("LTR\tTy3\t0\t0\nLTR\tTy1\t0\t0\n", "intact weight 0"),
], ids=["no_row", "zero_weight"])
def test_a_library_the_ratios_cannot_draw_from_is_refused(world, ratios, said):
    d, lib = world
    dfam_library(d, {k: v for k, v in lib.items() if "LTR/" in k})
    (d / "r3.tsv").write_text(ratios)
    p = burnin(d, 4, "300kb", 8, "-n_intact", 40, lib="dfam.fa", ratios="r3.tsv", check=False)
    assert p.returncode != 0
    err = [ln for ln in p.stderr.splitlines() if ln.startswith("Error:")]
    assert len(err) == 1 and said in err[0] and "dfam.fa" in err[0] and "-r" in err[0], p.stderr
    assert not (d / "burnin.fasta").exists()


def test_the_bundled_library_and_ratios_match(repo):
    import gzip

    from printe import cutpaste_common as cc
    from printe.paths import config_file
    with gzip.open(repo / "data" / "maize_rice_arab_curated_TE.lib.gz", "rt") as fh:
        counts = Counter(cc.parse_family(ln[1:].split()[0]) for ln in fh if ln.startswith(">"))
    for ratios in ("ratios.tsv", "ratios_ltr_only.tsv"):
        rows = cc.read_ratios(config_file(ratios))
        assert cc.library_ratio_check(counts, rows, "lib.fa", ratios) is None, ratios


def test_letters_that_are_not_dna_in_the_library_become_n(world):
    """A library's stray X (masking) or other non-DNA letter must not reach the genome:
    genometools, which LTR_peel runs, refuses a chunk holding one and drops it."""
    d, lib = world
    write_fasta(d / "lib.fa", {name: seq[:40] + "x" + seq[41:80] + "X*" + seq[82:]
                               for name, seq in lib.items()})
    p = burnin(d, 25, "400kb", 3, "-n_intact", 30, "-p_frag", 8)
    genome = "".join(read_fasta(d / "burnin.fasta").values())
    assert not set(genome) - set("ACGTRYKMSWBDHVN")
    assert f"{3 * len(lib)} letter(s) that are not DNA (e.g. X) read as N" in p.stderr


def test_the_evolution_library_reader_turns_non_dna_letters_into_n(tmp_path, capsys):
    from printe.nest_inserter import read_library
    (tmp_path / "lib.fa").write_text(">a#LTR/Gypsy\nacgtx\nRYn-\n>b#DNA/DTA\nACGT\n")
    assert read_library(str(tmp_path / "lib.fa")) == [("a#LTR/Gypsy", "ACGTNRYNN"), ("b#DNA/DTA", "ACGT")]
    assert "2 letter(s) that are not DNA" in capsys.readouterr().err
