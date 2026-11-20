"""Invariants of every step of a run that nests, deletes, leaves solo LTRs, repays
cut-and-paste debt, gives births and biases insertions toward genes, checked from its
intermediate files (--keep_temps): the BEDs PrinTE writes, their element IDs (e<G>.<K>,
shared by the pieces of one element, G the generation that inserted it, K its order on its
chromosome), te_classify's survey against a count of its own, the mutator's new-TE report
and the births.
All coordinates are PrinTE BED: 0-based, half-open."""

import re
from collections import Counter, defaultdict

import pytest

from printe import te_classify as tc
from tests.conftest import _seed_dir, log_steps, run_printe, unexpected_error_lines
from tests.unit.insert_helpers import check_step, read_fasta

pytestmark = pytest.mark.slow

EID = re.compile(r"^e(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$")
# Cut-and-paste families common, so deletions (uniform: -k 0) excise intact ones.
CP_RATIOS = (
    "# class\tsuperfamily\tintact\tfragmented\ttransposition\n"
    "DNA\tDTC\t0.2\t0.2\tcutpaste\nDNA\tDTM\t0.2\t0.2\tcutpaste\n"
    "MITE\tDTC\t0.1\t0.1\tcutpaste\nMITE\tDTM\t0.1\t0.1\tcutpaste\n"
    "DNA\tHelitron\t0.1\t0.1\tcopypaste\nLINE\tunknown\t0.1\t0.1\tcopypaste\n"
    "LTR\tCopia\t0.1\t0.1\tcopypaste\nLTR\tunknown\t0.1\t0.1\tcopypaste\n"
)
STEPS = (100, 200, 300)


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    d = _seed_dir(tmp_path_factory.mktemp("invariants"))
    (d / "cp_ratios.tsv").write_text(CP_RATIOS)
    run_printe(d, "-sz", "60kb", "-cn", "2", "-P", "10", "-pb", "3000", "-itp", "15", "-ftp",
               "5", "-cl", "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "cp_ratios.tsv", "-k", "0",
               "-ir", "3e-2", "-dr", "6e-3", "-br", "2e-3", "-cbi", "5", "-cb", "2000",
               "-m", "1e-5", "-ge", "300", "-st", "100", "-t", "2", "-s", "7", "--no_postproc",
               "--keep_temps")
    return d


def rows(path):
    return [ln.split("\t") for ln in path.read_text().splitlines()]


def lengths(fasta):
    return {c: len(s) for c, s in read_fasta(fasta).items()}


def eid(r):
    g, k = EID.match(r[6]).groups()
    return int(g), int(k)


def base(name):
    """The name before its first ';' (the tags that follow are its history)."""
    return name.split(";")[0]


def is_gene(name):
    return "#" not in base(name)


def is_frag(name):
    return base(name).split("#")[0].endswith("_FRAG")


def is_solo(name):
    return base(name).endswith("_SOLO")


def test_the_run_exercises_every_process(run):
    log = (run / "pipeline.log").read_text()
    assert "Computing euchromatin/heterochromatin intervals" in log  # chromatin bias
    steps = log_steps(log)
    assert sorted(steps) == list(STEPS)
    nested = sum(";NESTED_IN:" in r[3] for g in STEPS for r in rows(run / f"gen{g}_nest.bed")
                 if eid(r)[0] == g)
    solos = sum(is_solo(r[3]) for r in rows(run / "gen300_final.bed"))
    deleted = sum(int(re.search(r"^Selected (\d+) removal events", b, re.M).group(1))
                  for _, b in steps.values())
    born = sum(int(re.search(r"^Number of born TEs to insert: (\d+)", b, re.M).group(1))
               for _, b in steps.values())
    repaid = [int(m) for _, b in steps.values()
              for m in re.findall(r"^Cut-and-paste relocation: \d+ excised element\(s\) -> (\d+) "
                                  r"re-inserted", b, re.M)]
    # over seeds 1-10, in the three steps: 16-247 nested insertions, 24-106 deletions, 11-27
    # births, 1-11 cut-and-paste re-insertions, and 1-18 solo LTRs at generation 300; every
    # test of this file passes for each of those seeds
    assert nested and solos and deleted and born and sum(repaid), (nested, solos, deleted, born, repaid)
    assert unexpected_error_lines((run / "pipeline.error").read_text()) == []


def test_every_bed_has_seven_columns_sorted_in_bounds_and_without_overlaps(run):
    beds = [("burnin.bed", "burnin.fasta")]
    beds += [(f"gen{g}_{kind}.bed", f"gen{g}_{kind}.fasta") for g in STEPS for kind in ("nest", "final")]
    for bed, fasta in beds:
        size = lengths(run / fasta)
        prev = None
        for r in rows(run / bed):
            assert len(r) == 7 and EID.match(r[6]), (bed, r)
            start, end = int(r[1]), int(r[2])
            assert 0 <= start < end <= size[r[0]], (bed, r)
            if prev and prev[0] == r[0]:
                assert int(prev[2]) <= start, (bed, prev, r)  # sorted, no overlap
            assert prev is None or prev[0] <= r[0], (bed, prev, r)
            prev = r


def test_each_insertion_step_is_what_its_log_says(run):
    # the genome before the step is the mutator's output; the step's library is the clean
    # one at the first step, then the library of the generation before
    log = (run / "pipeline.log").read_text()
    for g, (_seed, body) in log_steps(log).items():
        before = "burnin.bed" if g == STEPS[0] else f"gen{g - 100}_final.bed"
        lib = "tiny_TE.lib" if g == STEPS[0] else f"gen{g - 100}_final.lib"
        bad, _origin = check_step(run / f"gen{g}_mut.fa", run / before, run / f"gen{g}_nest.fasta",
                                  run / f"gen{g}_nest.bed", run / lib, body,
                                  birth_lib=run / "tiny_TE.lib", generation=g)
        assert bad == [], (g, bad[:5])


def test_element_ids_number_each_steps_elements_from_zero(run):
    for r in rows(run / "burnin.bed"):  # the burn-in: generation 0, K in coordinate order
        assert eid(r)[0] == 0, r
    per_chrom = defaultdict(list)
    for r in rows(run / "burnin.bed"):
        per_chrom[r[0]].append(eid(r)[1])
    assert all(ks == list(range(len(ks))) for ks in per_chrom.values()), per_chrom
    for g in STEPS:
        for kind in ("nest", "final"):
            pieces = defaultdict(list)
            for r in rows(run / f"gen{g}_{kind}.bed"):
                pieces[(r[0], r[6])].append(r)
            for (_chrom, e), rs in pieces.items():
                # rows sharing an element ID are the pieces of one element
                bases = {base(r[3]).replace("_FRAG#", "#") for r in rs}
                assert len(bases) == 1 and len({(r[4], r[5]) for r in rs}) == 1, (g, kind, e, rs)
                assert eid(rs[0])[0] <= g, (g, kind, e)
        new = defaultdict(set)
        for r in rows(run / f"gen{g}_nest.bed"):
            if eid(r)[0] == g:
                new[r[0]].add(eid(r)[1])
        for chrom, ks in new.items():  # the step's new TEs: K from 0 with no gap
            assert sorted(ks) == list(range(len(ks))), (g, chrom, sorted(ks))


def test_the_mutators_new_tes_are_the_steps_new_elements(run):
    for g in STEPS:
        report = (run / f"gen{g}_newte.txt").read_text()
        new = [r for r in rows(run / f"gen{g}_nest.bed") if eid(r)[0] == g]
        assert int(re.search(r"^New TEs:  (\d+)$", report, re.M).group(1)) == len(
            {(r[0], r[6]) for r in new})
        assert int(re.search(r"^New TE pieces:  (\d+)$", report, re.M).group(1)) == len(new)


def test_only_the_steps_new_tes_get_the_partial_mutation(run):
    # mode 4 changes bases inside the rows of the step's new TEs and nowhere else
    for g in STEPS:
        before, after = read_fasta(run / f"gen{g}_nest.fasta"), read_fasta(run / f"gen{g}_newte.fa")
        spans = defaultdict(list)
        for r in rows(run / f"gen{g}_nest.bed"):
            if eid(r)[0] == g:
                spans[r[0]].append((int(r[1]), int(r[2])))
        changed = 0
        for c, seq in before.items():
            assert len(seq) == len(after[c])
            for i, (a, b) in enumerate(zip(seq, after[c])):
                if a != b:
                    changed += 1
                    assert any(s <= i < e for s, e in spans[c]), (g, c, i)
        assert changed, g


def own_count(path):
    """Rows by category, and TEs with the pieces of one element counted once, from the
    element IDs and marks alone: a gene in several rows is disrupted; a TE in several rows or
    marked _FRAG is a fragment, else a solo when marked _SOLO, else intact."""
    bed = rows(path)
    pieces = Counter((r[0], r[6]) for r in bed)
    n = Counter()
    for r in bed:
        split = pieces[(r[0], r[6])] > 1
        if is_gene(r[3]):
            n["gene_disrupted" if split else "gene"] += 1
        elif split or is_frag(r[3]):
            n["fragment"] += 1
        else:
            n["solo" if is_solo(r[3]) else "intact"] += 1
    n["te"] = len({k for k in pieces if not is_gene(next(r[3] for r in bed if (r[0], r[6]) == k))})
    return n


def test_the_survey_agrees_with_a_count_from_the_element_ids(run):
    for name in ["burnin.bed"] + [f"gen{g}_{k}.bed" for g in STEPS for k in ("nest", "final")]:
        s = tc.survey(tc.read_bed(str(run / name)))
        n = own_count(run / name)
        assert (s.n_intact, s.n_solo, s.n_fragment, s.n_gene, s.n_gene_disrupted, s.n_te) == (
            n["intact"], n["solo"], n["fragment"], n["gene"], n["gene_disrupted"], n["te"]), name


def test_the_born_tes_are_logged_and_inserted(run):
    for g, (_seed, body) in log_steps((run / "pipeline.log").read_text()).items():
        m = re.search(r"^Number of born TEs to insert: (\d+) \(lambda (\S+) = birth_rate (\S+) "
                      r"x N0 (\d+) x generations (\d+)\)$", body, re.M)
        assert m, g
        born, lam, rate, n0, gens = m.groups()
        assert float(lam) == pytest.approx(float(rate) * int(n0) * int(gens), rel=1e-5)
        assert len(re.findall(r"^Insertion on \S+: .* \(born\)$", body, re.M)) == int(born), g


def test_surviving_elements_keep_their_sequence_through_the_excision(run):
    # Excision removes whole rows (or leaves a solo LTR); an element with one row before and
    # after it, under the same name, has the same sequence.
    for g in STEPS:
        before, after = read_fasta(run / f"gen{g}_newte.fa"), read_fasta(run / f"gen{g}_final.fasta")
        def single(path):
            out = defaultdict(list)
            for r in rows(path):
                out[(r[0], r[6])].append(r)
            return {k: v[0] for k, v in out.items() if len(v) == 1}
        pre, post = single(run / f"gen{g}_nest.bed"), single(run / f"gen{g}_final.bed")
        kept = [k for k in post if k in pre and pre[k][3] == post[k][3]]
        assert kept, g
        for k in kept:
            a, b = pre[k], post[k]
            seq_a = before[a[0]][int(a[1]):int(a[2])]
            seq_b = after[b[0]][int(b[1]):int(b[2])]
            assert seq_a == seq_b, (g, k)
