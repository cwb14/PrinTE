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


def _build_files():
    files = [REPO / "nextflow.config", REPO / "main.nf", REPO / "Dockerfile", REPO / "Makefile"]
    files += sorted((REPO / "nf").rglob("*.config")) + sorted((REPO / "nf").rglob("*.nf"))
    files += sorted((REPO / "containers").glob("*"))
    files += sorted((REPO / ".github" / "workflows").glob("*.yml"))
    files.append(REPO / "examples" / "arabidopsis" / "config.sh")
    return [f for f in files if f.is_file()]


def test_every_image_tag_names_the_release():
    tags = {}
    for f in _build_files():
        for tag in IMAGE_TAG.findall(f.read_text()):
            tags.setdefault(str(f.relative_to(REPO)), []).append(tag)
    # The docker and singularity profiles, AWS Batch, and the tutorial, which step 00 builds
    # from the checkout when this tag is not published yet.
    for where in ("nextflow.config", "nf/conf/awsbatch.config", "examples/arabidopsis/config.sh"):
        assert where in tags, f"{where} names no ghcr.io/cwb14/printe image"
    wrong = {f: t for f, t in tags.items() if any(tag != VERSION for tag in t)}
    assert not wrong, f"image tags other than {VERSION}: {wrong}"


def test_apptainer_definition_builds_this_checkout_as_the_dockerfile_does():
    """printe.def builds the image from the checkout's own code, so it works before the
    version's image is published. It must put the same files in the same places, set the
    same environment and start from the same base as the Dockerfile's runtime stage."""
    definition = (REPO / "containers/printe.def").read_text()
    dockerfile = (REPO / "Dockerfile").read_text()
    assert "ghcr.io" not in definition.split("%files", 1)[0], "must not start from a published image"
    assert re.search(r"^From: (\S+)", definition, re.M).group(1) == re.findall(
        r"^FROM (\S+)", dockerfile, re.M)[-1]
    files = dict(line.split() for line in re.search(
        r"^%files\n(.*?)(?=^%)", definition, re.M | re.S).group(1).strip().splitlines())
    for src, dest in re.findall(r"^COPY --from=build /src/(\S+) (/opt/printe/\S+)$", dockerfile, re.M):
        assert files.get(src) == dest, f"{src} -> {dest} is in the Dockerfile but not printe.def"
    entry = re.search(r"^COPY --chmod=0755 (\S+) (\S+)$", dockerfile, re.M).groups()
    assert files.get(entry[0]) == entry[1]
    env = dict(re.findall(r"^\s+export (\w+)=(\S+)$", definition, re.M))
    for name, value in re.findall(r"(PRINTE_\w+)=(\S+)", dockerfile):
        assert env.get(name) == value, f"{name}={value} differs between Dockerfile and printe.def"
    post = re.search(r"^%post\n(.*?)(?=^%)", definition, re.M | re.S).group(1)
    # pip builds the wheel in /src, so every data file pyproject.toml names must be there
    data_files = re.search(r"^\[tool\.setuptools\.data-files\]\n(.*?)(?=^\[|\Z)",
                           (REPO / "pyproject.toml").read_text(), re.M | re.S).group(1)
    for name in re.findall(r'"([^"]+)"', data_files.split("=", 1)[1]):
        assert files.get(name) == f"/src/{name}" or re.search(
            rf"^\s+cp \S+/{re.escape(name)} \.", post, re.M), f"{name} is not in /src for pip"
    assert "-f /src/environment.yml" in post and "pip install --no-deps" in post
    assert "KMER2LTR_REF" in post and "make ltr-mutator PREFIX=/opt/conda" in post


@pytest.mark.skipif(shutil.which("make") is None, reason="needs make")
def test_make_apptainer_builds_this_checkout():
    r = subprocess.run(["make", "-n", "-C", str(REPO), "apptainer"],
                       capture_output=True, text=True, check=True)
    assert f"printe_{VERSION}.sif containers/printe.def" in r.stdout, r.stdout
    assert "--build-arg" not in r.stdout


def test_pipeline_and_recipe_versions_name_the_release():
    manifest = re.search(r"^\s*version\s*=\s*'([^']+)'",
                         (REPO / "nextflow.config").read_text(), re.MULTILINE)
    recipe = re.search(r'set version = "([^"]+)"', (REPO / "conda/meta.yaml").read_text())
    assert manifest.group(1) == VERSION
    assert recipe.group(1) == VERSION
