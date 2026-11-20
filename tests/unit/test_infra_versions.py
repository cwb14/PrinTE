"""Every container tag and version pin in the build files names the release in
printe.__version__, so a version bump cannot leave one behind."""

import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
VERSION = re.search(
    r'^__version__ = "([^"]+)"', (REPO / "src/printe/__init__.py").read_text(), re.MULTILINE
).group(1)
IMAGE_TAG = re.compile(r"ghcr\.io/cwb14/printe:([^\s'\"]+)")


def _apptainer_defaults(text):
    """{name: default} from an Apptainer definition's %arguments section."""
    m = re.search(r"^%arguments\n(.*?)(?=^%|\Z)", text, re.MULTILINE | re.DOTALL)
    if not m:
        return {}
    pairs = (line.strip().split("=", 1) for line in m.group(1).splitlines())
    return {p[0].strip(): p[1].strip() for p in pairs if len(p) == 2}


def _with_build_args(path):
    """The file's text, with an Apptainer definition's {{ NAME }} placeholders filled in
    from its own %arguments defaults, as `apptainer build` does without --build-arg."""
    text = path.read_text()
    if path.suffix == ".def":
        for name, value in _apptainer_defaults(text).items():
            text = re.sub(r"\{\{\s*" + re.escape(name) + r"\s*\}\}", value, text)
    return text


def _build_files():
    files = [REPO / "nextflow.config", REPO / "main.nf", REPO / "Dockerfile", REPO / "Makefile"]
    files += sorted((REPO / "nf").rglob("*.config")) + sorted((REPO / "nf").rglob("*.nf"))
    files += sorted((REPO / "containers").glob("*"))
    files += sorted((REPO / ".github" / "workflows").glob("*.yml"))
    return [f for f in files if f.is_file()]


def test_every_image_tag_names_the_release():
    tags = {}
    for f in _build_files():
        for tag in IMAGE_TAG.findall(_with_build_args(f)):
            tags.setdefault(str(f.relative_to(REPO)), []).append(tag)
    # The docker and singularity profiles, AWS Batch, and the Apptainer definition.
    for where in ("nextflow.config", "nf/conf/awsbatch.config", "containers/printe.def"):
        assert where in tags, f"{where} names no ghcr.io/cwb14/printe image"
    wrong = {f: t for f, t in tags.items() if any(tag != VERSION for tag in t)}
    assert not wrong, f"image tags other than {VERSION}: {wrong}"


def test_apptainer_definition_defaults_to_the_release():
    defaults = _apptainer_defaults((REPO / "containers/printe.def").read_text())
    assert defaults.get("VERSION") == VERSION


@pytest.mark.skipif(shutil.which("make") is None, reason="needs make")
def test_make_apptainer_builds_the_release_image():
    r = subprocess.run(["make", "-n", "-C", str(REPO), "apptainer"],
                       capture_output=True, text=True, check=True)
    assert f"--build-arg VERSION={VERSION}" in r.stdout, r.stdout
    assert f"printe_{VERSION}.sif" in r.stdout


def test_pipeline_and_recipe_versions_name_the_release():
    manifest = re.search(r"^\s*version\s*=\s*'([^']+)'",
                         (REPO / "nextflow.config").read_text(), re.MULTILINE)
    recipe = re.search(r'set version = "([^"]+)"', (REPO / "conda/meta.yaml").read_text())
    assert manifest.group(1) == VERSION
    assert recipe.group(1) == VERSION
