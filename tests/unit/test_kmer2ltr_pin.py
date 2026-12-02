"""PrinTE.sh's ensure_kmer2ltr with an existing clone: one at an earlier commit of the pinned
branch moves to KMER2LTR_REF by itself; anything else is left alone and pointed out."""
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _function(name):
    text = (ROOT / "PrinTE.sh").read_text()
    return re.search(rf"^{name}\(\) {{\n.*?^}}\n", text, re.M | re.S).group(0)


def _git(cwd, *args):
    return subprocess.run(["git", "-C", str(cwd), "-c", "user.name=t", "-c", "user.email=t@t",
                           *args], check=True, capture_output=True, text=True).stdout.strip()


def _commit(repo, text):
    (repo / "Kmer2LTR.py").write_text(text)
    _git(repo, "add", "Kmer2LTR.py")
    _git(repo, "commit", "-qm", text)
    return _git(repo, "rev-parse", "HEAD")


def _setup(tmp_path):
    """An origin with the old commit on 'legacy', a clone of it, then a newer commit upstream
    that the clone has not fetched. Returns (clone, old, new)."""
    origin = tmp_path / "origin"
    origin.mkdir()
    _git(origin, "init", "-q")
    _git(origin, "checkout", "-q", "-b", "legacy")
    old = _commit(origin, "print('old')\n")
    clone = tmp_path / "Kmer2LTR"
    subprocess.run(["git", "clone", "-q", "-b", "legacy", str(origin), str(clone)], check=True)
    new = _commit(origin, "print('new')\n")
    return clone, old, new


def _ensure(tmp_path, clone, ref):
    script = (f"KMER2LTR_DIR='{clone}'; KMER2LTR_REF={ref}; LOG='{tmp_path}/log'; "
              f"ERR='{tmp_path}/err'\n" + _function("ensure_kmer2ltr") +
              'ensure_kmer2ltr\necho "head=$kmer2ltr_head"\n')
    return subprocess.run(["bash", "-c", script], capture_output=True, text=True)


def test_an_older_clean_clone_moves_to_the_pinned_commit(tmp_path):
    clone, old, new = _setup(tmp_path)
    r = _ensure(tmp_path, clone, new)
    assert r.returncode == 0, r.stderr
    assert "Warning" not in r.stdout + r.stderr
    assert f"head={new}" in r.stdout and _git(clone, "rev-parse", "HEAD") == new
    assert f"moved from {old[:7]} to {new[:7]}" in (tmp_path / "log").read_text()


def test_a_clone_with_local_edits_is_left_alone_and_pointed_out(tmp_path):
    clone, old, new = _setup(tmp_path)
    (clone / "Kmer2LTR.py").write_text("print('mine')\n")
    r = _ensure(tmp_path, clone, new)
    assert "Warning:" in r.stdout and f"is at {old[:7]}, not {new[:7]}" in r.stdout
    assert _git(clone, "rev-parse", "HEAD") == old
    assert (clone / "Kmer2LTR.py").read_text() == "print('mine')\n"


def test_a_clone_off_the_pinned_line_is_left_alone_and_pointed_out(tmp_path):
    clone, old, new = _setup(tmp_path)
    _git(clone, "checkout", "-q", "-b", "mine")
    mine = _commit(clone, "print('mine')\n")
    r = _ensure(tmp_path, clone, new)
    assert "Warning:" in r.stdout and f"is at {mine[:7]}" in r.stdout
    assert _git(clone, "rev-parse", "HEAD") == mine
