"""seq_divergence's JC69 distance d = -3/4 ln(1 - 4p/3) is defined for p < 0.75; at and above
it the distance saturates and the raw p is reported instead, as for an undefined K2P."""

import gzip
import math
import os
import subprocess
import sys

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from printe import paths
from printe import seq_divergence as sd
from printe.seq_divergence import calculate_divergence


def test_jc69_follows_the_formula_up_to_p_075():
    raw, _, jc69, raw_t, _, jc69_t = calculate_divergence(35, 35, 30, 100, 1e-8)  # p = 0.70
    assert raw == pytest.approx(0.70)
    assert jc69 == pytest.approx(-0.75 * math.log(1 - 4 * 0.70 / 3))
    assert jc69_t == pytest.approx(jc69 / (2 * 1e-8))
    assert raw_t == pytest.approx(0.70 / (2 * 1e-8))


@pytest.mark.parametrize("n_ts,n_tv,nident", [(40, 35, 25), (50, 30, 20)])  # p = 0.75, 0.80
def test_jc69_saturates_at_p_075_and_above(n_ts, n_tv, nident):
    raw, _, jc69, *_ = calculate_divergence(n_ts, n_tv, nident, 100, 1e-8)
    assert jc69 == raw


def test_small_distances_are_unchanged():
    raw, k2p, jc69, *_ = calculate_divergence(3, 1, 96, 100, 1e-8)  # p = 0.04
    assert raw == pytest.approx(0.04)
    assert jc69 == pytest.approx(-0.75 * math.log(1 - 4 * 0.04 / 3))
    assert k2p == pytest.approx(-0.5 * math.log((1 - 2 * 0.03 - 0.01) * math.sqrt(1 - 2 * 0.01)))


# --- Saved alignments: blastn is the slow part of processing a TE library, so its output
# for the bundled library ships with PrinTE and is read back in place of running it. ---

OUTFMT = "6 qseqid sseqid sstart send slen qstart qend qlen length nident btop"


def records(*pairs):
    return [SeqRecord(Seq(seq), id=name, description=name) for name, seq in pairs]


def test_saved_alignments_come_back_as_they_were_saved(tmp_path):
    recs = records(("a#LTR/Copia", "ACGTACGT"), ("b#LTR/Gypsy", "TTGACA"), ("c#LTR/Copia", "GG"))
    lines = [["a\ta\t1\t8", "a\ta\t1\t4"], [], ["c\tc\t1\t2"]]
    key = sd.records_key(recs, OUTFMT)
    saved = tmp_path / "x.alignments.gz"
    sd.save_alignments(str(saved), key, recs, lines, "blastn: test")
    assert sd.load_alignments(str(saved), key, recs) == lines
    # the same alignments always give the same bytes, so the shipped file can be checked
    again = tmp_path / "y.alignments.gz"
    sd.save_alignments(str(again), key, recs, lines, "blastn: test")
    assert saved.read_bytes() == again.read_bytes()


@pytest.mark.parametrize("other", [
    records(("a#LTR/Copia", "ACGTACGA"), ("b#LTR/Gypsy", "TTGACA"), ("c#LTR/Copia", "GG")),  # a base
    records(("a#LTR/Copia", "ACGTACGT"), ("B#LTR/Gypsy", "TTGACA"), ("c#LTR/Copia", "GG")),  # a name
    records(("b#LTR/Gypsy", "TTGACA"), ("a#LTR/Copia", "ACGTACGT"), ("c#LTR/Copia", "GG")),  # the order
    records(("a#LTR/Copia", "ACGTACGT"), ("b#LTR/Gypsy", "TTGACA")),                         # one fewer
], ids=["base", "name", "order", "fewer"])
def test_alignments_saved_for_other_sequences_are_not_used(tmp_path, other):
    recs = records(("a#LTR/Copia", "ACGTACGT"), ("b#LTR/Gypsy", "TTGACA"), ("c#LTR/Copia", "GG"))
    saved = tmp_path / "x.alignments.gz"
    sd.save_alignments(str(saved), sd.records_key(recs, OUTFMT), recs, [["x"], [], ["y"]], "blastn: test")
    assert sd.load_alignments(str(saved), sd.records_key(other, OUTFMT), other) is None
    assert sd.load_alignments(str(saved), sd.records_key(recs, OUTFMT + " evalue"), recs) is None


def test_a_damaged_alignments_file_is_not_used(tmp_path):
    recs = records(("a#LTR/Copia", "ACGTACGT"), ("b#LTR/Gypsy", "TTGACA"))
    key = sd.records_key(recs, OUTFMT)
    saved = tmp_path / "x.alignments.gz"
    sd.save_alignments(str(saved), key, recs, [["l1", "l2"], ["l3"]], "blastn: test")
    text = gzip.decompress(saved.read_bytes()).decode()
    cut = tmp_path / "cut.alignments.gz"
    cut.write_bytes(gzip.compress(text[: text.rindex("l3")].encode()))  # its last line is gone
    assert sd.load_alignments(str(cut), key, recs) is None
    half = tmp_path / "half.alignments.gz"
    half.write_bytes(saved.read_bytes()[:40])  # the download stopped
    assert sd.load_alignments(str(half), key, recs) is None
    assert sd.load_alignments(str(tmp_path / "none.gz"), key, recs) is None


def test_the_bundled_alignments_are_those_of_the_bundled_library():
    """Change maize_rice_arab_curated_TE.lib.gz and this fails until the alignments are made
    again (data/README.md): PrinTE would align the library afresh in every run."""
    with gzip.open(paths.data_file("maize_rice_arab_curated_TE.lib.gz"), "rt") as f:
        ltr = [r for r in SeqIO.parse(f, "fasta") if "LTR" in r.description]
    saved = sd.load_alignments(str(paths.data_file("maize_rice_arab_curated_TE.lib.alignments.gz")),
                               sd.records_key(ltr, OUTFMT), ltr)
    assert saved is not None and len(saved) == len(ltr)
    assert sum(1 for lines in saved if lines) > 1000  # nearly every LTR-RT aligns with itself


@pytest.mark.needs_blast
def test_saved_alignments_give_the_table_that_blastn_gives(tmp_path, tiny_lib):
    def run(*args, env=None):
        return subprocess.run([sys.executable, "-m", "printe.seq_divergence", "-i", str(tiny_lib),
                               "--miu", "1e-8", *args], cwd=tmp_path, capture_output=True, text=True, env=env)

    p = run("-o", "fresh.txt", "--save_alignments", "tiny.alignments.gz")
    assert p.returncode == 0, p.stderr
    assert len((tmp_path / "fresh.txt").read_text().splitlines()) > 1
    # read back where there is no blastn at all
    bare = tmp_path / "bin"
    bare.mkdir()
    no_blast = dict(os.environ, PATH=str(bare))
    p = run("-o", "saved.txt", "--alignments", "tiny.alignments.gz", env=no_blast)
    assert p.returncode == 0, p.stderr
    assert "blastn not run" in p.stdout
    assert (tmp_path / "saved.txt").read_text() == (tmp_path / "fresh.txt").read_text()
    # another rate changes the ages only, and still needs no blastn
    p = run("-o", "rate.txt", "--miu", "2e-8", "--alignments", "tiny.alignments.gz", env=no_blast)
    assert p.returncode == 0, p.stderr
    fresh, rate = ([ln.split("\t") for ln in (tmp_path / n).read_text().splitlines()[1:]]
                   for n in ("fresh.txt", "rate.txt"))
    assert [r[:8] for r in fresh] == [r[:8] for r in rate]
    assert any(int(a[9]) != int(b[9]) for a, b in zip(fresh, rate)) or all(int(a[9]) == 0 for a in fresh)
    # without the file, or with one for another library, blastn runs as before
    p = run("-o", "none.txt", "--alignments", "missing.gz", env=no_blast)
    assert p.returncode != 0 and "blastn not found" in p.stderr
