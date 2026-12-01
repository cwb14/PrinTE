"""scripts/check_release_refs.py finds every pinned image, tag and release file (offline)."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _module():
    spec = importlib.util.spec_from_file_location(
        "check_release_refs", ROOT / "scripts" / "check_release_refs.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_finds_images_tags_and_release_files():
    mod = _module()
    files = [
        ("README.md", "apptainer pull printe.sif docker://ghcr.io/cwb14/printe:1.0.4\n"
                      "git clone --depth 1 --branch v1.0.4 https://github.com/cwb14/PrinTE.git\n"),
        ("steps/10.sh", 'URL=${URL:-https://github.com/cwb14/PrinTE/releases/download/'
                        'v1.0.4/full_results.tar.gz}\n'),
        ("printe.def", "From: ghcr.io/cwb14/printe:{{ VERSION }}\n"
                       "#  apptainer pull docker://ghcr.io/cwb14/printe:1.0.4\n"),
        ("grid.md", "curl -LO https://raw.githubusercontent.com/cwb14/PrinTE/v1.0.4/scripts/x.sh\n"),
    ]
    refs = mod.find_refs(files)
    assert refs == {
        ("image", "ghcr.io/cwb14/printe:1.0.4"): ["README.md:1", "printe.def:2"],
        ("git tag/branch", "github.com/cwb14/PrinTE v1.0.4"): ["README.md:2"],
        ("release file", "https://github.com/cwb14/PrinTE/releases/download/v1.0.4/"
                         "full_results.tar.gz"): ["steps/10.sh:1"],
        ("pinned file", "https://raw.githubusercontent.com/cwb14/PrinTE/v1.0.4/scripts/x.sh"):
            ["grid.md:1"],
    }


def test_the_changelog_and_tests_are_not_checked():
    mod = _module()
    assert mod.SKIP.match("CHANGELOG.md") and mod.SKIP.match("tests/unit/test_x.py")
    assert not mod.SKIP.match("docs/install.md")


def test_the_repository_pins_the_release_this_checkout_is():
    # Every printe image the docs name carries this checkout's version, so a release
    # never ships docs that point at another one.
    import re

    mod = _module()
    version = re.search(r'__version__ = "([^"]+)"',
                        (ROOT / "src/printe/__init__.py").read_text()).group(1)
    tags = {ref.rsplit(":", 1)[1] for kind, ref in mod.find_refs(mod.tracked_files())
            if kind == "image" and "/printe:" in ref}
    assert tags == {version}, tags
