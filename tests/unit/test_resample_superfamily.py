"""Per-step library resampling (extract_intact_TEs --weight_by) keeps each superfamily's lengths."""
import os
import random
import subprocess
import sys
from pathlib import Path

SRC = str(Path(__file__).resolve().parents[2] / "src")


def run(module, cwd, *args):
    return subprocess.run([sys.executable, "-m", f"printe.{module}", *map(str, args)], cwd=cwd,
                          capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=SRC))


def fasta_lengths(path):
    out, name = [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            out.append([name, 0])
        else:
            out[-1][1] += len(line)
    return out


def test_resampling_keeps_ltr_lengths_when_the_class_mix_differs(tmp_path):
    # The genome's LTR-RTs already have the guide's LTR-RT lengths, but the genome holds
    # far more LTR-RTs (40 of 50) than the guide (10 of 70). Resampling must leave the
    # LTR-RT lengths where they are; one density over all classes shortens them, because
    # the guide's many short DNA TEs overlap the short LTR-RTs.
    r = random.Random(1)
    ltr_lens = [300 + 50 * k for k in range(20)]          # 300 .. 1250 bp
    dna_lens = [150 + 10 * k for k in range(30)]          # 150 .. 440 bp
    rows, at = [], 100
    for k, n in enumerate(ltr_lens * 2 + dna_lens[:10]):
        name = f"L{k}#LTR/Copia~LTRlen:20" if k < 40 else f"D{k}#DNA/DTA"
        rows.append(("chr1", at, at + n, name, "ACGT", "+"))
        at += n + 50
    (tmp_path / "g.fa").write_text(">chr1\n" + "".join(r.choice("ACGT") for _ in range(at + 100)) + "\n")
    (tmp_path / "g.bed").write_text("".join("\t".join(map(str, x)) + "\n" for x in rows))
    guide = [(f"GL{k}#LTR/Copia~LTRlen:20", n) for k, n in enumerate(ltr_lens[::2])] + \
            [(f"GD{k}#DNA/DTA", n) for k, n in enumerate(dna_lens * 2)]
    (tmp_path / "guide.fa").write_text("".join(f">{h}\n{'A' * n}\n" for h, n in guide))
    p = run("extract_intact_TEs", tmp_path, "--bed", "g.bed", "--genome", "g.fa",
            "--out_fasta", "lib.fa", "--weight_by", "guide.fa", "--seed", 7)
    assert p.returncode == 0, p.stderr
    out = [n for h, n in fasta_lengths(tmp_path / "lib.fa") if "#LTR/" in h]
    guide_mean = sum(ltr_lens[::2]) / 10
    mean = sum(out) / len(out)
    assert abs(mean - guide_mean) < 0.1 * guide_mean, (mean, guide_mean)
    assert len(out) == 40                                  # the superfamily keeps its records


def test_a_guide_far_from_every_copy_keeps_the_copies_as_they_are(capsys):
    # Two library members of 5000 and 5001 bp make a guide density a bp or so wide, so copies
    # of about 5030 bp all get a guide density of 0: there is nothing to resample toward.
    from printe import extract_intact_TEs as eit
    from printe import rng
    entries = [(f"te{k}#DNA/DTH", "A" * (5030 + k % 3)) for k in range(6)]
    guide = {"g1#DNA/DTH": 5000, "g2#DNA/DTH": 5001}
    out = eit.weighted_resample(entries, None, "x", rand=rng.np_rng(1, rng.LIBRARY_KDE),
                                precomputed_guide_lengths=guide)
    assert out == entries
    assert "not resampled by length" in capsys.readouterr().err
