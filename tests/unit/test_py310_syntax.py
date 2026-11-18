"""Guard: src/printe must stay importable on Python 3.10/3.11 (requires-python >=3.10).

ast.parse(feature_version=...) does not reject PEP 701 f-strings, so scan the token
stream instead: a string literal inside an f-string replacement field that uses the
same quote delimiter as the enclosing f-string is valid only on 3.12+.
"""
import io
import pathlib
import sys
import tokenize

import pytest

SRC = pathlib.Path(__file__).resolve().parents[2] / "src" / "printe"

pytestmark = pytest.mark.skipif(
    sys.version_info < (3, 12), reason="needs the 3.12+ f-string tokenizer")


def _delim(tok):
    s = tok.lstrip("fFrRbBuU")
    return s[:3] if s[:3] in ('"""', "'''") else s[:1]


def nested_same_quote(source):
    """Return line numbers of same-delimiter strings nested in f-string fields."""
    bad, stack = [], []
    for t in tokenize.generate_tokens(io.StringIO(source).readline):
        if t.type == tokenize.FSTRING_START:
            d = _delim(t.string)
            if stack and stack[-1] == d:
                bad.append(t.start[0])
            stack.append(d)
        elif t.type == tokenize.FSTRING_END:
            stack.pop()
        elif t.type == tokenize.STRING and stack and _delim(t.string) == stack[-1]:
            bad.append(t.start[0])
    return bad


def test_detector_flags_pep701_fstring():
    assert nested_same_quote('x = 1\ny = f"{"a" if x else "b"}"\n') == [2, 2]
    assert nested_same_quote("x = 1\ny = f\"{'a' if x else 'b'}\"\n") == []


def test_no_py312_only_fstrings_in_package():
    offenders = []
    for p in sorted(SRC.rglob("*.py")):
        for ln in nested_same_quote(p.read_text()):
            offenders.append(f"{p.relative_to(SRC)}:{ln}")
    assert not offenders, offenders
