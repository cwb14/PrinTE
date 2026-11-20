"""LTR_fasta_header_appender joins seq_divergence rows to library records by sequence id,
the header's first word (seq_divergence reports record.id as qseqid)."""

import sys

from printe import LTR_fasta_header_appender as appender

DOMAINS = (
    "qseqid\tsseqid\tqlen\tslen\ttot_len\traw_d\tK2P_d\tJC69_d\traw_T\tK2P_T\tJC69_T"
    "\tn_transition\tn_transversion\tblast_count\n"
    "TE1#LTR/Gypsy\tTE1#LTR/Gypsy\t3000\t3000\t300\t0.0100\t0.0101\t0.0101\t0\t0\t0\t2\t1\t2\n"
    "TE3#LTR/Copia\tTE3#LTR/Copia\t2000\t2000\t250\t0.0200\t0.0202\t0.0202\t0\t0\t0\t3\t2\t2\n"
)
LIBRARY = (
    ">TE1#LTR/Gypsy curated from rice, 2019\nACGTACGTAC\n"
    ">TE2#LTR/Copia\nACGTACGTAC\n"
    ">TE3#LTR/Copia\nACGTACGTAC\n"
)


def headers(tmp_path, monkeypatch, capsys, *extra):
    (tmp_path / "lib.fa").write_text(LIBRARY)
    (tmp_path / "lib.txt").write_text(DOMAINS)
    monkeypatch.setattr(sys, "argv", ["LTR_fasta_header_appender", "-fasta", str(tmp_path / "lib.fa"),
                                      "-domains", str(tmp_path / "lib.txt"), "-div_type", "none",
                                      *extra])
    appender.main()
    return [line[1:] for line in capsys.readouterr().out.splitlines() if line.startswith(">")]


def test_header_with_a_description_gets_its_ltr_length(tmp_path, monkeypatch, capsys):
    assert headers(tmp_path, monkeypatch, capsys) == [
        "TE1#LTR/Gypsy~LTRlen:300", "TE2#LTR/Copia", "TE3#LTR/Copia~LTRlen:250"]


def test_exclude_no_hits_keeps_a_described_header_that_has_a_hit(tmp_path, monkeypatch, capsys):
    assert headers(tmp_path, monkeypatch, capsys, "-exclude_no_hits") == [
        "TE1#LTR/Gypsy~LTRlen:300", "TE3#LTR/Copia~LTRlen:250"]
