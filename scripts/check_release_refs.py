#!/usr/bin/env python3
"""Check that every container image, git tag and release file the docs pin exists.

Run before tagging a release and again after it: the README's first install command, the
tutorial's clone and its last step all fetch pinned things, and a user who meets a missing
one never comes back. Before the tag, only the new version's own image, tag and release
files may be missing; after it, nothing may.

    python scripts/check_release_refs.py          # table of every pinned reference
    python scripts/check_release_refs.py -v       # also where each one is named

Exit status: 0 when all exist, 1 when any is missing, 2 when one could not be checked.
Needs network access and git; nothing else beyond Python's standard library.
"""

import argparse
import json
import re
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Where users meet pinned references. The changelog records history and tests use their
# own fixtures, so neither is checked.
SKIP = re.compile(r"^(CHANGELOG\.md|tests/)")

IMAGE = re.compile(r"\bghcr\.io/([\w.-]+)/([\w.-]+):([\w.+-]+)")
RELEASE_FILE = re.compile(
    r"https://github\.com/([\w.-]+)/([\w.-]+)/releases/download/([^/\s]+)/([^\s)\"'}`]+)")
CLONE_REF = re.compile(
    r"--branch\s+(\S+)\s+https://github\.com/([\w.-]+)/([\w.-]+?)(?:\.git)?(?=[\s)`]|$)")
RAW_FILE = re.compile(r"https://raw\.githubusercontent\.com/[\w.-]+/[\w.-]+/[^/\s]+/[^\s)\"'`]+")


def tracked_files():
    out = subprocess.run(["git", "-C", str(ROOT), "ls-files"], capture_output=True,
                         text=True, check=True).stdout
    for rel in out.splitlines():
        if SKIP.match(rel):
            continue
        path = ROOT / rel
        try:
            yield rel, path.read_text()
        except (UnicodeDecodeError, OSError):
            continue                     # binary or unreadable: nothing to check


def find_refs(files):
    """{(kind, ref): [file:line, ...]} for every pinned reference in (name, text) pairs."""
    refs = {}
    for rel, text in files:
        for n, line in enumerate(text.splitlines(), 1):
            for m in IMAGE.finditer(line):
                refs.setdefault(("image", m.group(0)), []).append(f"{rel}:{n}")
            for m in RELEASE_FILE.finditer(line):
                refs.setdefault(("release file", m.group(0)), []).append(f"{rel}:{n}")
            for m in RAW_FILE.finditer(line):
                refs.setdefault(("pinned file", m.group(0)), []).append(f"{rel}:{n}")
            for m in CLONE_REF.finditer(line):
                tag, owner, repo = m.groups()
                ref = f"github.com/{owner}/{repo} {tag}"
                refs.setdefault(("git tag/branch", ref), []).append(f"{rel}:{n}")
    return refs


def _open(req, timeout=30):
    return urllib.request.urlopen(req, timeout=timeout)


def image_exists(ref):
    owner, name, tag = IMAGE.fullmatch(ref).groups()
    with _open(f"https://ghcr.io/token?scope=repository:{owner}/{name}:pull") as r:
        token = json.load(r)["token"]
    req = urllib.request.Request(
        f"https://ghcr.io/v2/{owner}/{name}/manifests/{tag}", method="HEAD",
        headers={"Authorization": f"Bearer {token}", "Accept": ", ".join([
            "application/vnd.oci.image.index.v1+json",
            "application/vnd.oci.image.manifest.v1+json",
            "application/vnd.docker.distribution.manifest.list.v2+json",
            "application/vnd.docker.distribution.manifest.v2+json"])})
    try:
        with _open(req):
            return True
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return False
        raise


def release_file_exists(url):
    try:
        with _open(urllib.request.Request(url, method="HEAD")):
            return True
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return False
        raise


def git_ref_exists(ref):
    repo, tag = ref.split(" ")
    r = subprocess.run(["git", "ls-remote", f"https://{repo}.git", f"refs/tags/{tag}",
                        f"refs/heads/{tag}"], capture_output=True, text=True, timeout=60,
                       env={"GIT_TERMINAL_PROMPT": "0", "PATH": "/usr/bin:/bin:/usr/local/bin"})
    if r.returncode != 0:
        raise RuntimeError(r.stderr.strip() or f"git ls-remote exited {r.returncode}")
    return bool(r.stdout.strip())


CHECKS = {"image": image_exists, "release file": release_file_exists,
          "pinned file": release_file_exists, "git tag/branch": git_ref_exists}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="list every file:line that names each reference")
    args = ap.parse_args(argv)

    refs = find_refs(tracked_files())
    status = {"found": 0, "MISSING": 0, "UNCHECKED": 0}
    for (kind, ref), where in sorted(refs.items()):
        try:
            state = "found" if CHECKS[kind](ref) else "MISSING"
        except Exception as e:               # network trouble: say so, do not guess
            state = "UNCHECKED"
            where = [f"({e})", *where]
        status[state] += 1
        print(f"{state:9}  {kind:14}  {ref}")
        if args.verbose or state != "found":
            shown = where if args.verbose else where[:3]
            more = len(where) - len(shown)
            print(" " * 11 + ", ".join(shown) + (f" (+{more} more)" if more else ""))
    print(f"\n{status['found']} found, {status['MISSING']} missing, "
          f"{status['UNCHECKED']} could not be checked")
    if status["UNCHECKED"]:
        return 2
    return 1 if status["MISSING"] else 0


if __name__ == "__main__":
    sys.exit(main())
