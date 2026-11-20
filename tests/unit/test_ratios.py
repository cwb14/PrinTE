import pytest

from printe.paths import config_file


def rows(name):
    return [
        ln.split("\t")
        for ln in config_file(name).read_text().splitlines()
        if ln.strip() and not ln.startswith("#")
    ]


@pytest.mark.parametrize("name", ["ratios.tsv", "ratios_ltr_only.tsv"])
def test_shipped_ratios_parse(name):
    got = rows(name)
    assert got
    for r in got:
        assert len(r) >= 4, r
        float(r[2])
        float(r[3])


@pytest.mark.parametrize("name", ["ratios.tsv", "ratios_ltr_only.tsv"])
def test_weights_are_non_negative(name):
    for r in rows(name):
        assert float(r[2]) >= 0 and float(r[3]) >= 0, r


def test_transposition_column_only_uses_known_values():
    for r in rows("ratios.tsv"):
        if len(r) > 4 and r[4].strip():
            assert r[4].strip().lower() in ("cutpaste", "copypaste"), r


def test_default_ratios_weights_sum_to_about_one():
    total = sum(float(r[2]) for r in rows("ratios.tsv"))
    assert total == pytest.approx(1.0, abs=0.02)


def test_ltr_only_file_puts_all_its_weight_on_ltr():
    got = rows("ratios_ltr_only.tsv")
    total = sum(float(r[2]) for r in got)
    ltr = sum(float(r[2]) for r in got if r[0] == "LTR")
    assert total == pytest.approx(1.0, abs=0.02)
    assert ltr == pytest.approx(total, abs=1e-9)


def test_fixture_ratios_cover_every_family_in_the_fixture_library(tiny_lib, tiny_ratios):
    import re

    fams = set()
    for line in tiny_lib.read_text().splitlines():
        if line.startswith(">"):
            m = re.match(r">[^#]+#([^/]+)/([^~\s]+)", line)
            assert m, line
            fams.add((m.group(1), m.group(2)))
    declared = {
        (r[0], r[1])
        for r in [
            ln.split("\t")
            for ln in tiny_ratios.read_text().splitlines()
            if ln.strip() and not ln.startswith("#")
        ]
    }
    assert fams <= declared, fams - declared


# zcat data/maize_rice_arab_curated_TE.lib.gz | grep '>' | cut -d'#' -f2- | sort | uniq -c
LTR_LIBRARY_COUNTS = {"Gypsy": 502, "Copia": 464, "unknown": 84, "Ty3": 25, "TRIM": 19, "CRM": 4}


def test_ltr_only_weights_are_the_bundled_library_counts():
    total = sum(LTR_LIBRARY_COUNTS.values())
    assert total == 1098
    got = {r[1]: (float(r[2]), float(r[3])) for r in rows("ratios_ltr_only.tsv") if float(r[2]) > 0}
    assert got == {sf: (round(n / total, 6),) * 2 for sf, n in LTR_LIBRARY_COUNTS.items()}
    header = [ln for ln in config_file("ratios_ltr_only.tsv").read_text().splitlines()
              if ln.startswith("#")]
    text = "\n".join(header)
    assert "maize_rice_arab_curated_TE.lib.gz" in text and "1098" in text
    for sf, n in LTR_LIBRARY_COUNTS.items():
        assert f"{n} LTR/{sf}" in text, sf
    assert "Approximately" not in text


def test_fixture_ratios_header_is_a_comment(tiny_ratios):
    from printe.cutpaste_common import read_ratios

    lines = [ln for ln in tiny_ratios.read_text().splitlines() if ln.strip()]
    data = [ln for ln in lines if not ln.lstrip().startswith("#")]
    assert len(read_ratios(str(tiny_ratios))) == len(data)
    assert all(ln.split("\t")[0] in ("DNA", "LINE", "LTR", "MITE", "SINE") for ln in data)


@pytest.mark.parametrize("name", ["ratios.tsv", "ratios_ltr_only.tsv"])
def test_skipping_comment_rows_leaves_the_family_draws_unchanged(name):
    """Reading the shipped files' comment rows as families of weight 0 gives the same draws
    as skipping them: a weight-0 entry is never drawn and does not move the draws of the
    others (same families, same order of random() calls)."""
    import random

    from printe.cutpaste_common import read_ratios

    path = config_file(name)
    old = []
    for line in path.read_text().splitlines():
        parts = line.strip().split()
        if len(parts) < 3:
            continue
        try:
            w = float(parts[2])
        except ValueError:
            w = 0.0
        old.append(((parts[0], parts[1]), w))
    new = [(r.family, r.intact) for r in read_ratios(str(path))]
    assert len(old) > len(new)
    for k in (1, 7, 42):
        a = random.Random(k).choices([f for f, _ in old], weights=[w for _, w in old], k=5000)
        b = random.Random(k).choices([f for f, _ in new], weights=[w for _, w in new], k=5000)
        assert a == b
