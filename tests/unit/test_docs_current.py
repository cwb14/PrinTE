"""The docs name the current annotator, outputs and score weights."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_docs_do_not_mention_synltr():
    files = list((ROOT / "docs").glob("*.md")) + [ROOT / "scripts" / "discover_ltr.sh"]
    bad = [f.name for f in files if "synltr" in f.read_text().lower()]
    assert not bad, f"synLTR still named in: {bad}"


def test_grid_doc_alpha_order():
    text = " ".join((ROOT / "docs" / "grid-search.md").read_text().split())
    assert "weights genome size most heavily" not in text


def test_docs_name_ltrquest_outputs():
    text = (ROOT / "docs" / "track1-past-to-present.md").read_text()
    assert "_depth0_clean_ltr.tsv" in text
    assert "p_dist" in text


def test_grid_doc_example_band_is_the_stated_2_percent():
    import re
    text = (ROOT / "docs" / "grid-search.md").read_text()
    mx = int(re.search(r"--mxgs (\d+)", text).group(1))
    mn = int(re.search(r"--mngs (\d+)", text).group(1))
    mid = (mx + mn) / 2
    assert "±2%" in text
    assert abs((mx - mid) / mid - 0.02) < 1e-6 and abs((mid - mn) / mid - 0.02) < 1e-6
