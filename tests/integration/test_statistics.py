"""Statistical checks of whole runs, pooled over seeds, each with a stated tolerance of 4
standard deviations: insertion, deletion and birth counts against their Poisson expectations,
the mutation each cohort of TEs carries (its partial window in the step that inserted it plus
every later step), and chromatin bias moving insertions toward genes."""

import math
import os
import re
from collections import defaultdict

import pytest

from tests.conftest import LOCATION_VARS, _seed_dir, log_steps, run_printe
from tests.unit.insert_helpers import read_fasta, read_records, revcomp

pytestmark = pytest.mark.slow

SEEDS = (1, 2, 3)
G = 100        # generations per step
MU = 1e-4      # substitutions per bp per generation
DECAY = 1.4e-6  # ltr_mutator's decay rate for the partial window of a new TE
BUFFER = 1000  # -cb: bp on either side of a gene where -cbi weighs insertions
FIXED = ("-sz", "200kb", "-cn", "2", "-P", "5", "-itp", "12", "-ftp", "5", "-cl", "tiny_TE.lib",
         "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv", "-F", "1e-5,5e-6", "-m", "1e-5",
         "-ge", "200", "-st", str(G), "-t", "1", "--no_postproc", "--keep_temps")
VARIABLE = ("-sz", "200kb", "-cn", "4", "-P", "10", "-itp", "15", "-ftp", "5", "-cl",
            "tiny_TE.lib", "-c", "tiny_cds.fa", "-r", "tiny_ratios.tsv", "-ir", "1e-3", "-dr",
            "1e-3", "-br", "5e-3", "-cb", str(BUFFER), "-m", str(MU), "-ge", "200", "-st", str(G),
            "-t", "1", "--no_postproc", "--keep_temps")


def runs(root, args, settings):
    """One run per (name, extra arguments)."""
    env = {k: v for k, v in os.environ.items() if k not in LOCATION_VARS}

    def one(item):
        name, extra = item
        d = root / name
        d.mkdir()
        run_printe(_seed_dir(d), *args, *extra, env=env)
        return name, d

    return dict(one(item) for item in settings)


def bases(fasta):
    return sum(len(s) for s in read_fasta(fasta).values())


def within_4_sigma(observed, expected, variance, what):
    z = (observed - expected) / math.sqrt(variance)
    assert abs(z) <= 4, f"{what}: observed {observed}, expected {expected:.1f}, z = {z:.2f}"
    return z


def test_insertion_and_deletion_counts_are_poisson_with_the_fixed_rates(tmp_path):
    # lambda = rate x genome size x generations: insertions on the genome the inserter reads,
    # deletions on the genome the exciser reads
    done = runs(tmp_path, FIXED, [(f"s{s}", ("-s", str(s))) for s in SEEDS])
    ins = dele = lam_ins = lam_del = 0
    for d in done.values():
        for gen, (_seed, body) in log_steps((d / "pipeline.log").read_text()).items():
            ins += int(re.search(r"^Simulated total TE insertions to perform: (\d+)$", body, re.M)[1])
            dele += int(re.search(r"^Calculated number of TE excisions: (\d+)$", body, re.M)[1])
            lam_ins += 1e-5 * bases(d / f"gen{gen}_mut.fa") * G
            lam_del += 5e-6 * bases(d / f"gen{gen}_newte.fa") * G
    within_4_sigma(ins, lam_ins, lam_ins, "insertions")
    within_4_sigma(dele, lam_del, lam_del, "deletions")


@pytest.fixture(scope="module")
def variable(tmp_path_factory):
    """Variable-rate runs with births, without chromatin bias (-cbi 1) and with it (10)."""
    root = tmp_path_factory.mktemp("variable")
    return runs(root, VARIABLE, [(f"s{s}_b{b}", ("-s", str(s), "-cbi", str(b)))
                                 for s in SEEDS for b in (1, 10)])


def test_birth_counts_are_poisson_with_the_starting_genomes_tes(variable):
    born = lam = 0
    for d in variable.values():
        n0 = int(re.search(r"^birth_N0\t(\d+)$", (d / "printe_state.tsv").read_text(), re.M)[1])
        for _gen, (_seed, body) in log_steps((d / "pipeline.log").read_text()).items():
            born += int(re.search(r"^Number of born TEs to insert: (\d+)", body, re.M)[1])
            lam += 5e-3 * n0 * G
    within_4_sigma(born, lam, lam, "births")


def born_tes(d, gen):
    """{(chrom, element ID): (library record, strand)} of the TEs born in step gen."""
    body = log_steps((d / "pipeline.log").read_text())[gen][1]
    order, out = defaultdict(int), {}
    for m in re.finditer(r"^Insertion on (\S+): Inserted TE '([^']*)' at position \d+, "
                         r"strand=([+-]), TSD=\S+( \(born\))?$", body, re.M):
        chrom, k = m[1], order[m[1]]
        order[chrom] += 1
        if m[4]:
            out[(chrom, f"e{gen}.{k}")] = (m[2], m[3])
    return out


def test_a_cohort_carries_its_partial_window_and_every_later_step(variable):
    # A TE born in the step that ends at generation g is a copy of a clean-library record.
    # At generation N it carries mu x ((N - g) + w) substitutions per site: every step after
    # its own, plus its partial window in its own step, of mean w (a truncated exponential on
    # [0, G]); G / 2 for these rates. Compared per cohort as mismatches, with the multiple
    # hits of the JC69 model, over the born TEs still in one piece. Over seeds 1-10 in threes
    # every check of this file stays within 2.6 standard deviations (2.9 for the ten seeds
    # pooled), and the near-gene shares differ by 8.6-11 standard errors.
    lib = {name: seqs[0] for name, seqs in read_records(variable["s1_b1"] / "tiny_TE.lib").items()}
    window = 1 / DECAY - G / math.expm1(DECAY * G)
    last = 200
    for k_gen in (100, 200):
        d_site = MU * ((last - k_gen) + window)
        p = 0.75 * (1 - math.exp(-4 * d_site / 3))
        observed = expected = variance = n = 0
        for d in variable.values():
            genome = read_fasta(d / f"gen{last}_final.fasta")
            pieces = defaultdict(list)
            for ln in (d / f"gen{last}_final.bed").read_text().splitlines():
                r = ln.split("\t")
                pieces[(r[0], r[6])].append(r)
            for key, (name, strand) in born_tes(d, k_gen).items():
                rows = pieces.get(key, [])
                if len(rows) != 1 or rows[0][3].split(";")[0] != name or rows[0][5] != strand:
                    continue  # split, deleted or a solo LTR now
                r = rows[0]
                seq = genome[r[0]][int(r[1]):int(r[2])].upper()
                seq = seq if strand == "+" else revcomp(seq)
                ref = lib[name]
                assert len(seq) == len(ref), (key, name)
                observed += sum(a != b for a, b in zip(seq, ref))
                expected += len(ref) * p
                # sites mutate independently, and the window adds its spread to the TE's sites
                variance += len(ref) * p * (1 - p) + (len(ref) * MU) ** 2 * G ** 2 / 12
                n += 1
        assert n >= 50, (k_gen, n)
        within_4_sigma(observed, expected, variance, f"born at generation {k_gen} ({n} TEs)")


def windows(genes, length):
    """The insertion points within BUFFER bp of a gene, [start - BUFFER, end + BUFFER],
    merged, as half-open intervals over the points 0..length."""
    out = []
    for a, c in sorted((max(0, s - BUFFER), min(length + 1, e + BUFFER + 1)) for s, e in genes):
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], c))
        else:
            out.append((a, c))
    return out


def shifted(genes, point, shift):
    """The genes after `shift` bp land at `point`: genes after it move, and one that spans
    it splits in two."""
    out = []
    for s, e in genes:
        if e <= point:
            out.append((s, e))
        elif s >= point:
            out.append((s + shift, e + shift))
        else:
            out += [(s, point), (point + shift, e + shift)]
    return out


def near_gene_insertions(d, bias):
    """Insertions that landed within BUFFER bp of a gene, with their expectation and
    variance. Each step's logged insertions are replayed on the genes of the step's input
    BED, which shift, or split, as each TE and its TSD land. At each insertion the point is
    near a gene with probability bias x W / (L + 1 + (bias - 1) x W), for the W window points
    among the L + 1 points of its chromosome at that moment."""
    near = expected = variance = n = 0
    steps = log_steps((d / "pipeline.log").read_text())
    for gen in (100, 200):
        before = "burnin.bed" if gen == 100 else f"gen{gen - G}_final.bed"
        genes = defaultdict(list)
        for ln in (d / before).read_text().splitlines():
            r = ln.split("\t")
            if "#" not in r[3].split(";")[0]:
                genes[r[0]].append((int(r[1]), int(r[2])))
        length = {c: len(seq) for c, seq in read_fasta(d / f"gen{gen}_mut.fa").items()}
        size = defaultdict(int)  # bp of each new TE, its pieces added up
        for ln in (d / f"gen{gen}_nest.bed").read_text().splitlines():
            r = ln.split("\t")
            if r[6].startswith(f"e{gen}."):
                size[(r[0], r[6])] += int(r[2]) - int(r[1])
        order = defaultdict(int)
        for m in re.finditer(r"^Insertion on (\S+): Inserted TE '[^']*' at position (\d+), "
                             r"strand=[+-], TSD=(\S+)", steps[gen][1], re.M):
            chrom, point, tsd = m[1], int(m[2]), m[3]
            k = order[chrom]
            order[chrom] += 1
            wins = windows(genes[chrom], length[chrom])
            w = sum(c - a for a, c in wins)
            p = bias * w / (length[chrom] + 1 + (bias - 1) * w)
            near += any(a <= point < c for a, c in wins)
            expected += p
            variance += p * (1 - p)
            n += 1
            shift = size[(chrom, f"e{gen}.{k}")] + (0 if tsd == "NA" else len(tsd))
            genes[chrom] = shifted(genes[chrom], point, shift)
            length[chrom] += shift
    return near, expected, variance, n


def test_chromatin_bias_draws_insertions_toward_genes_by_its_weight(variable):
    shares = {}
    for b in (1, 10):
        near = expected = variance = n = 0
        for name, d in variable.items():
            if name.endswith(f"_b{b}"):
                o, e, v, k = near_gene_insertions(d, b)
                near, expected, variance, n = near + o, expected + e, variance + v, n + k
        within_4_sigma(near, expected, variance, f"insertions near genes with -cbi {b}")
        shares[b] = (near / n, n)
    (p1, n1), (p10, n10) = shares[1], shares[10]
    se = math.sqrt(p1 * (1 - p1) / n1 + p10 * (1 - p10) / n10)
    assert p10 - p1 > 4 * se, shares
