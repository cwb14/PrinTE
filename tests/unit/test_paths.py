import os
import subprocess
import sys

import pytest

from printe import paths


def test_config_file_finds_bundled_ratios():
    p = paths.config_file("ratios.tsv")
    assert p.is_file()
    assert p.read_text().lstrip().startswith("#")


def test_ltr_only_ratios_also_bundled():
    assert paths.config_file("ratios_ltr_only.tsv").is_file()


def test_env_override_wins(tmp_path, monkeypatch):
    fake = tmp_path / "maize_rice_arab_curated_TE.lib.gz"
    fake.write_bytes(b"")
    monkeypatch.setenv("PRINTE_DATA", str(tmp_path))
    assert paths.data_file("maize_rice_arab_curated_TE.lib.gz") == fake


def test_missing_file_names_every_location_searched(tmp_path, monkeypatch):
    monkeypatch.setenv("PRINTE_DATA", str(tmp_path))
    with pytest.raises(FileNotFoundError) as e:
        paths.data_file("nope.fa.gz")
    msg = str(e.value)
    assert "'nope.fa.gz'" in msg and str(tmp_path) in msg
    # 'make fetch-data' downloads one file only, and this is not it
    assert "fetch-data" not in msg


@pytest.mark.parametrize("name, fetched", [("ltr-db.fa.gz", True), ("TAIR10.cds.fa.gz", False)])
def test_only_the_file_fetch_data_downloads_points_to_it(tmp_path, monkeypatch, name, fetched):
    monkeypatch.setenv("PRINTE_DATA", str(tmp_path / "env"))
    monkeypatch.setattr(paths, "_PKG", tmp_path / "checkout" / "src" / "printe")
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "prefix"))
    with pytest.raises(FileNotFoundError) as e:
        paths.data_file(name)
    msg = str(e.value)
    for where in ("env", "checkout", "prefix"):
        assert str(tmp_path / where) in msg, msg
    assert ("Run 'make fetch-data'" in msg) == fetched, msg


def test_an_installed_package_finds_its_data_without_activation(tmp_path, monkeypatch):
    # A conda package copies data/ to <prefix>/share/printe/data, and only activating the
    # environment sets PRINTE_DATA; an environment's python run by its path is not activated.
    share = tmp_path / "share" / "printe" / "data"
    share.mkdir(parents=True)
    lib = share / "only_in_share.fa.gz"
    lib.write_bytes(b"")
    monkeypatch.delenv("PRINTE_DATA", raising=False)
    monkeypatch.setattr(sys, "prefix", str(tmp_path))
    assert paths.data_file("only_in_share.fa.gz") == lib
    with pytest.raises(FileNotFoundError) as e:
        paths.data_file("nope.fa.gz")
    assert str(share) in str(e.value)


def test_a_missing_bundled_file_is_reported_in_one_line(tmp_path, monkeypatch):
    monkeypatch.setenv("PRINTE_DATA", str(tmp_path / "env"))
    monkeypatch.setattr(paths, "_PKG", tmp_path / "checkout" / "src" / "printe")
    monkeypatch.setattr(sys, "prefix", str(tmp_path / "prefix"))
    with pytest.raises(SystemExit) as e:
        paths.main(["TAIR10.cds.fa.gz"])
    msg = str(e.value.code)
    assert msg.startswith("Error: could not find 'TAIR10.cds.fa.gz'"), msg
    assert "\n" not in msg and str(tmp_path / "env") in msg, msg


def test_a_mistyped_name_says_it_is_not_bundled_and_lists_the_names(tmp_path):
    # a typo is not a missing download: say so, and list what can be asked for
    env = dict(os.environ, PRINTE_DATA=str(tmp_path))
    p = subprocess.run([sys.executable, "-m", "printe.paths", "TAIR10.cds.fa"], capture_output=True,
                       text=True, env=env)
    assert p.returncode != 0
    assert p.stderr.startswith("Error: 'TAIR10.cds.fa' is not a file PrinTE bundles"), p.stderr
    assert p.stderr.count("\n") == 1, p.stderr
    for name in paths.CONFIG_FILES + paths.DATA_FILES:
        assert name in p.stderr, name
    assert "PRINTE_DATA" not in p.stderr, p.stderr
