"""The docs describe PrinTE as the code now is: its annotator, options, outputs, score,
files and fixtures, and their links resolve."""
import importlib.util
import re
from pathlib import Path

import pytest

import printe
from printe.grid import build_composite_matrix, compare_genomes
from printe.te_classify import is_eid

ROOT = Path(__file__).resolve().parents[2]
README = ROOT / "README.md"
# The page that describes the simulator, its options, outputs and start from your own genome
SIMULATOR = ROOT / "docs" / "simulator.md"
DOCS = sorted((ROOT / "docs").glob("*.md"))
# The pages that describe PrinTE as it is. CHANGELOG.md is history and names what was.
CURRENT = [README, *DOCS, ROOT / "CONTRIBUTING.md", ROOT / "data" / "README.md",
           ROOT / "tests" / "data" / "README.md", ROOT / "conda" / "README.md"]
OPTION = r"(?<![\w-])(--?[A-Za-z][\w-]*)"


def _flat(path):
    """The page's text with each run of whitespace made one space, as lines are wrapped."""
    return " ".join(path.read_text().split())


def _commands(path, first_words):
    """The commands in the page's code blocks that start with one of first_words, with
    continued lines joined."""
    out, fence, cur = [], False, ""
    for line in path.read_text().splitlines():
        if line.lstrip().startswith("```"):
            fence, cur = not fence, ""
            continue
        if not fence:
            continue
        text = line.strip()
        cur += text.rstrip("\\") + " "
        if not text.endswith("\\"):
            if cur.strip().startswith(first_words):
                out.append(cur.split(" #")[0].strip())
            cur = ""
    return out


def test_docs_do_not_mention_synltr():
    files = list((ROOT / "docs").glob("*.md")) + [ROOT / "scripts" / "discover_ltr.sh"]
    bad = [f.name for f in files if "synltr" in f.read_text().lower()]
    assert not bad, f"synLTR still named in: {bad}"


def test_grid_doc_alpha_order():
    text = " ".join((ROOT / "docs" / "grid-search.md").read_text().split())
    assert "weights genome size most heavily" not in text


def test_docs_name_ltr_peel_outputs():
    # the page with the ancestor -> present commands, which read LTR_peel's tables
    text = (ROOT / "docs" / "track1-by-hand.md").read_text()
    assert "_depth0_clean_ltr.tsv" in text
    assert "p_dist" in text


def test_grid_doc_example_band_is_the_stated_2_percent():
    text = (ROOT / "docs" / "grid-search.md").read_text()
    mx = int(re.search(r"--mxgs (\d+)", text).group(1))
    mn = int(re.search(r"--mngs (\d+)", text).group(1))
    mid = (mx + mn) / 2
    assert "±2%" in text
    assert abs((mx - mid) / mid - 0.02) < 1e-6 and abs((mid - mn) / mid - 0.02) < 1e-6


# --- links ---------------------------------------------------------------------------

def _slug(heading):
    """GitHub's anchor for a Markdown heading."""
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", heading.strip().lower())
    return "".join(c for c in text if c.isalnum() or c in " -_").replace(" ", "-")


def _anchors(path):
    seen, out, fence = {}, set(), False
    for line in path.read_text().splitlines():
        if line.lstrip().startswith("```"):
            fence = not fence
            continue
        m = None if fence else re.match(r"(#{1,6})\s+(.*?)\s*#*\s*$", line)
        if m:
            s = _slug(m.group(2))
            out.add(f"{s}-{seen[s]}" if s in seen else s)
            seen[s] = seen.get(s, 0) + 1
    return out


def _links(path):
    fence = False
    for i, line in enumerate(path.read_text().splitlines(), 1):
        if line.lstrip().startswith("```"):
            fence = not fence
            continue
        if not fence:
            for m in re.finditer(r"!?\[[^\]]*\]\(([^)\s]+)\)", re.sub(r"`[^`]*`", "", line)):
                yield i, m.group(1)


@pytest.mark.parametrize("page", [README, *DOCS], ids=lambda p: p.name)
def test_links_and_anchors_resolve(page):
    bad = []
    for line, url in _links(page):
        if re.match(r"[a-z][a-z0-9+.-]*:", url):
            continue  # a web address
        target, _, anchor = url.partition("#")
        path = (page.parent / target).resolve() if target else page
        if not path.exists():
            bad.append(f"{page.name}:{line}: {url} (no such file)")
            continue
        md = path / "README.md" if path.is_dir() else path
        if anchor and md.suffix == ".md" and anchor not in _anchors(md):
            bad.append(f"{page.name}:{line}: {url} (no such heading)")
    assert not bad, "\n".join(bad)


def test_doc_pages_named_in_the_text_exist():
    bad = [f"{page.relative_to(ROOT)}: {m.group(0)}"
           for page in CURRENT for m in re.finditer(r"\bdocs/[\w.-]+\.md\b", page.read_text())
           if not (ROOT / m.group(0)).is_file()]
    assert not bad, bad


# --- what docs/simulator.md says the simulator does ----------------------------------

def test_simulator_doc_bed_example_has_the_seven_columns_printe_writes():
    text = SIMULATOR.read_text()
    block = re.search(r"The \*\*BED\*\* has.*?```text\n(.*?)```", text, re.S).group(1)
    rows = [r.split() for r in block.splitlines() if r.strip()]
    assert rows
    assert all(len(r) == 7 and is_eid(r[6]) for r in rows), rows
    bad = [p.name for p in CURRENT if "six tab-separated columns" in _flat(p)]
    assert not bad, bad


def test_every_printe_option_the_docs_use_is_in_the_help():
    src = (ROOT / "PrinTE.sh").read_text()
    known = set(re.findall(OPTION, src.split("print_help() {", 1)[1].split("\nEOF", 1)[0]))
    used = {}
    for page in [README, *DOCS]:
        for cmd in _commands(page, ("printe ", "bash PrinTE.sh ")):
            for opt in re.findall(OPTION, cmd):
                used.setdefault(opt, page.name)
    # the option bullets of the simulator page, - **`--opt`** - ...
    for m in re.finditer(r"^\s*(?:-|\d+\.) \*\*(.+?)\*\*", SIMULATOR.read_text(), re.M):
        for opt in re.findall(r"`(--?[A-Za-z][\w-]*)`", m.group(1)):
            used.setdefault(opt, SIMULATOR.name)
    assert len(used) > 40
    unknown = {o: p for o, p in used.items() if o not in known}
    assert not unknown, f"not in printe -h: {unknown}"


# --- the notes for AI assistants ------------------------------------------------------

AGENT_NOTES = ROOT / ".github" / "AGENTS.md"


def test_the_readme_points_ai_assistants_to_their_notes_out_of_sight():
    # An HTML comment: GitHub does not show it, an assistant reading the file does.
    text = README.read_text()
    m = re.search(r"<!--(.*?)-->", text, re.S)
    assert m and ".github/AGENTS.md" in m.group(1), "no comment naming .github/AGENTS.md"
    assert AGENT_NOTES.is_file()
    shown = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    assert "AGENTS.md" not in shown and "AI assistant" not in shown


def test_every_printe_option_the_agent_notes_name_is_in_the_help():
    src = (ROOT / "PrinTE.sh").read_text()
    known = set(re.findall(OPTION, src.split("print_help() {", 1)[1].split("\nEOF", 1)[0]))
    spans = re.findall(r"`([^`]+)`", AGENT_NOTES.read_text())
    named = {s for s in spans if re.fullmatch(OPTION, s)}
    for s in spans:
        if s.startswith(("printe ", "./printe.sif ")):
            named.update(re.findall(OPTION, s))
    assert len(named) >= 12, sorted(named)
    assert named <= known, sorted(named - known)


def _bullet(label, page=SIMULATOR):
    """The text of the page's bullet that opens with **label**."""
    m = re.search(rf"\*\*{re.escape(label)}\*\*(.*?)(?= - \*\*`|$)", _flat(page))
    assert m, f"no {page.name} bullet for {label}"
    return m.group(1)


def test_variable_rates_are_described_as_the_model_draws_them():
    bad = [p.name for p in CURRENT if "converted internally" in _flat(p)]
    assert not bad, bad
    bullet = _bullet("`--delete_rate`")
    assert "disrupted" in bullet and "per intact TE" not in bullet, bullet


def test_size_bounds_are_documented_in_decimal_units():
    bullet = _bullet("`--max_size` / `--min_size`")
    assert "1G = 1e9 bp" in bullet, bullet


def _help_text(option):
    """The description `printe -h` gives an option, continuation lines joined, without its
    default."""
    src = (ROOT / "PrinTE.sh").read_text()
    text = src.split("print_help() {", 1)[1].split("\nEOF", 1)[0]
    m = re.search(rf"^\s+-\w+,\s*{re.escape(option)} \S+\s+(.*?)(?=\n\s+-\w|\n\n)", text, re.M | re.S)
    assert m, f"{option} not in printe -h"
    return " ".join(m.group(1).split()).split(" (default", 1)[0]


@pytest.mark.parametrize("option", ["--insert_rate", "--delete_rate", "--birth_rate"])
def test_simulator_doc_rate_options_say_what_printe_h_says(option):
    said = _help_text(option)
    assert said.lower() in _bullet(f"`{option}`").lower(), (option, said)


def test_docs_list_the_keys_printe_writes_to_the_state_file():
    src = (ROOT / "PrinTE.sh").read_text()
    block = src.split("# PrinTE run state, read by --continue", 1)[1].split('> "${STATE}.tmp', 1)[0]
    written = set(re.findall(r"printf '(\w+)\\t", block))
    listed = set(re.findall(r"`(\w+)`", _bullet("`printe_state.tsv`", ROOT / "docs" / "run-folder.md")))
    assert {"master_seed", "step", "birth_N0", "start_bp"} <= written
    assert written <= listed, sorted(written - listed)


def test_docs_describe_the_mutator_check_the_driver_makes():
    api = re.search(r'^MUTATOR_API="([^"]+)"', (ROOT / "PrinTE.sh").read_text(), re.M).group(1)
    named = {m for p in CURRENT for m in re.findall(r"ltr_mutator api \d+", _flat(p))}
    assert named == {api}, named
    # only PrinTE's own build is rebuilt; a binary the user chose stops the run instead
    bad = [p.name for p in CURRENT if re.search(r"rebuilt in place", _flat(p))]
    assert not bad, bad


def test_docs_say_every_steps_debt_file_stays():
    bad = [p.name for p in CURRENT if re.search(r"The last one stays", _flat(p))]
    assert not bad, bad
    kept = _bullet("`gen<N>_cutpaste_debt.tsv`", ROOT / "docs" / "run-folder.md")
    assert "every step's file stays" in kept.lower(), kept


def test_simulator_doc_says_when_a_cut_and_paste_excision_is_not_repaid():
    # the inserter drops the debt of a family with no member left in the step's library
    text = _flat(SIMULATOR)
    assert "1.0 (the default) conserves copy number" not in text
    assert "its debt is dropped, with a log line" in text


def test_tutorial_quotes_what_printe_track1_prints_and_what_a_rerun_keeps():
    track1 = (ROOT / "src" / "printe" / "util" / "track1.py").read_text()
    text = _flat(ROOT / "examples" / "arabidopsis" / "README.md")
    for message in ("tip(s) not in the tree: ", "missing FASTA for tip(s): ",
                    "FASTA with no tip in the tree: "):
        assert message in track1 and f"`{message}...`" in text, message
    # printe-benchmark converts LTR_peel's 1-based starts, and THREADS changes only the speed
    for wrong in ("reads both as written", "You get our 10 settings",
                  "another `THREADS` value can also change", "Another `THREADS` value, or"):
        assert wrong not in text, wrong


def test_docs_describe_continue_at_ge_as_the_driver_runs_it():
    """--continue on a run already at -ge: nothing to do without --postproc, only the
    post-processing with it, the run's status kept; a smaller -ge is refused."""
    src = (ROOT / "PrinTE.sh").read_text()
    branch = re.search(r"if \(\( last_gen > generation_end \)\); then(.*?)\n  fi\n", src, re.S)
    assert branch, "PrinTE.sh no longer checks a --continue against -ge"
    refused, at_ge = branch.group(1).split("elif", 1)
    assert "die " in refused
    assert "nothing to do" in at_ge and "postproc_only=1" in at_ge, at_ge
    for line in (": post-processing only ===", "The run stopped early, as logged then:",
                 "so it stays unfinished."):
        assert line in src, line
    assert ("To add post-processing to a finished run, rerun its command with `--continue "
            "--postproc` and the same `-ge`: PrinTE runs only the post-processing and leaves the "
            "simulated generations as they are.") in _flat(SIMULATOR)
    page = _flat(ROOT / "docs" / "run-folder.md")
    for said in ("nothing to do", "`post-processing only`", "stays completed",
                 "stays stopped early", "stays unfinished, with a warning", "is refused"):
        assert said in page, said


def test_docs_quote_the_start_check_as_it_reports(tmp_path):
    from printe import te_classify
    fasta, bed = tmp_path / "start.fa", tmp_path / "start.bed"
    fasta.write_text(">chr1\n" + "A" * 100 + "\n")
    bed.write_text("chr1\t10\t50\tgene1\tNA\t+\nchr1\t20\t30\tTE1#LTR/Copia\tNA\t+\n")
    with pytest.raises(SystemExit) as e:
        te_classify.main(["check", "--bed", str(bed), "--fasta", str(fasta)])
    assert str(e.value.code).startswith(f"Error: {bed}:2: "), e.value.code
    page = _flat(ROOT / "docs" / "run-folder.md")
    assert "`Error: <your file>:<line>: ...`" in page
    # a start named like another run's output reaches post-processing as start_<its name>
    assert '"${gen0_dir}/start_$(basename "$start_bed")"' in (ROOT / "PrinTE.sh").read_text()
    assert "`gen100_final.bed` say, is labeled `start_gen100_final`" in page


def test_simulator_doc_states_the_seeds_the_driver_accepts():
    assert "must be below 2^64" in (ROOT / "PrinTE.sh").read_text()
    assert "a whole number from 0 to 2^64 - 1" in _bullet("`--seed` / `--threads`")


def test_purge_docstring_names_what_a_resumable_run_keeps():
    from printe.grid import purge_intermediates as purge
    kept = ["gen100_mut.txt", "gen100_cutpaste_debt.tsv", "printe_state.tsv",
            "genome_size_trajectory.tsv"]
    purged = [k for k in kept if any(Path(k).match(g) for g in purge._PURGE_GLOBS)]
    assert not purged, purged
    doc = " ".join(purge.__doc__.split())
    for name in ("gen<N>_mut.txt", "gen<N>_cutpaste_debt.tsv", "printe_state.tsv",
                 "genome_size_trajectory.tsv", "--continue"):
        assert name in doc, name


def test_no_doc_says_a_successful_run_leaves_only_a_banner():
    bad = [p.name for p in CURRENT if re.search(r"only (?:a|the) start banner", _flat(p))]
    assert not bad, bad


def test_no_doc_says_the_thread_count_changes_results():
    bad = [p.name for p in CURRENT
           if re.search(r"same thread count|Changing `-t` changes", _flat(p))]
    assert not bad, bad


@pytest.mark.parametrize("pattern, what", [
    (r"jellyfish", "kmer-jellyfish, which PrinTE no longer installs"),
    (r"(?<![\w*>])cutpaste_debt\.tsv", "cutpaste_debt.tsv (now gen<N>_cutpaste_debt.tsv)"),
    (r"\b(?:bin|data|grid|util)/\w+\.py\b", "a script path from before the package layout"),
    (r"\bguided_search\.py\b|`bedtools\.py", "a script name instead of its command"),
])
def test_no_doc_names_what_printe_no_longer_has(pattern, what):
    bad = [p.name for p in CURRENT if re.search(pattern, p.read_text())]
    assert not bad, f"{what} named in {bad}"


def test_python_modules_named_in_the_docs_exist():
    named = {m for p in CURRENT
             for m in re.findall(r"python -m (printe(?:\.\w+)+)", p.read_text())}
    assert named
    missing = sorted(m for m in named if importlib.util.find_spec(m) is None)
    assert not missing, missing


# --- the score -------------------------------------------------------------------------

def test_docs_state_the_score_defaults_of_the_code():
    default = build_composite_matrix.build_parser().get_default("dist_metric")
    nf_default = re.search(r"dist_metric\s*=\s*'(\w+)'",
                           (ROOT / "nextflow.config").read_text()).group(1)
    stated = {}
    for page in CURRENT:
        for m in re.finditer(r"--dist[-_]metric`?[^.]{0,40}?default `?(\w+)", _flat(page)):
            stated.setdefault(m.group(1), set()).add(page.name)
    assert "grid-search.md" in stated.get(default, set()), stated
    assert set(stated) == {default} == {nf_default}, stated
    bins = {int(n) for p in CURRENT for n in re.findall(r"(\d+) equal-width bins", _flat(p))}
    assert bins == {compare_genomes.RMS_BINS}, bins


# --- Nextflow ----------------------------------------------------------------------------

def test_docs_state_the_memory_of_a_retry_as_base_config_sets_it():
    base = ROOT / "nf" / "conf" / "base.config"
    conf = base.read_text()
    # a task is retried twice, its memory the label's times the attempt: 2x, then 3x
    assert re.search(r"^\s*maxRetries\s*=\s*2$", conf, re.M)
    scaled = re.findall(r"memory = \{ [\d.]+\.GB \* task\.attempt \}", conf)
    assert len(scaled) == conf.count("withLabel"), scaled
    bad = [p.name for p in [*CURRENT, base] if re.search(r"\bdoubl\w* (?:the )?memory|"
                                                         r"memory doubles", _flat(p), re.I)]
    assert not bad, bad
    for page in ("troubleshooting.md", "nextflow.md", "aws-batch.md"):
        assert re.search(r"two and then three times", _flat(ROOT / "docs" / page)), page


def test_documented_nextflow_commands_use_the_pipelines_parameter_names():
    # Nextflow reads --ins-start as a parameter named insStart, which the pipeline never
    # looks at, so a misspelt option in a documented command silently keeps the default.
    params = set(re.findall(r"^\s{4}(\w+)\s*=", (ROOT / "nextflow.config").read_text().split(
        "params {", 1)[1].split("\n}", 1)[0], re.M))
    for conf in (ROOT / "nf" / "conf").glob("*.config"):
        params |= set(re.findall(r"\bparams\.(\w+)\s*=", conf.read_text()))
    used, bad = 0, {}
    for page in [README, *DOCS]:
        for cmd in _commands(page, ("nextflow run",)):
            for opt in re.findall(r"(?<![\w-])--([A-Za-z][\w-]*)", cmd):
                used += 1
                if opt not in params:
                    bad.setdefault(page.name, []).append(f"--{opt}")
    assert used, "found no documented nextflow command with options"
    assert not bad, f"not parameters of the pipeline: {bad}"


# --- release bookkeeping -----------------------------------------------------------------

CHANGELOG = ROOT / "CHANGELOG.md"
CFF = ROOT / "CITATION.cff"
DAY = r"\d{4}-\d{2}-\d{2}"


def _release_problems(changelog, cff, version):
    """What is wrong with the release bookkeeping in the texts of CHANGELOG.md and
    CITATION.cff for the package version: the newest CHANGELOG version is this one, either
    "unreleased" or dated YYYY-MM-DD; every older version is dated; CITATION.cff names this
    version and carries a date-released only when the CHANGELOG dates the version, and then
    the same date."""
    heads = re.findall(r"^## \[([^\]]+)\](?: - (.+))?$", changelog, re.M)
    if not heads:
        return ["CHANGELOG.md has no '## [version] - date' heading"]
    (top, date), older = heads[0], heads[1:]
    date = (date or "").strip()
    problems = []
    if top != version:
        problems.append(f"the newest CHANGELOG version is {top}, the package is {version}")
    if date != "unreleased" and not re.fullmatch(DAY, date):
        problems.append(f"{top} is dated {date!r}, neither 'unreleased' nor YYYY-MM-DD")
    undated = [v for v, d in older if not re.fullmatch(DAY, (d or "").strip())]
    if undated:
        problems.append(f"older versions without a date: {undated}")
    if not re.search(rf"^version: {re.escape(version)}$", cff, re.M):
        problems.append(f"CITATION.cff does not say version: {version}")
    for released in re.findall(r"^date-released:(.*)$", cff, re.M):
        released = released.strip().strip("'\"")
        if date == "unreleased":
            problems.append(f"CITATION.cff has date-released {released}, but {top} is unreleased")
        elif released != date:
            problems.append(f"CITATION.cff has date-released {released}, the CHANGELOG {date}")
    return problems


def test_changelog_and_citation_agree_on_the_release():
    assert not _release_problems(CHANGELOG.read_text(), CFF.read_text(), printe.__version__)


def test_the_release_commit_keeps_the_bookkeeping_valid():
    """Releasing dates the CHANGELOG's version and adds that date to CITATION.cff."""
    changelog = re.sub(r"^(## \[[^\]]+\]) - unreleased$", r"\1 - 2031-02-03",
                       CHANGELOG.read_text(), count=1, flags=re.M)
    day = re.search(rf"^## \[[^\]]+\] - ({DAY})$", changelog, re.M).group(1)
    cff = re.sub(r"^date-released:.*\n", "", CFF.read_text(), flags=re.M)
    cff = re.sub(r"^(version: .*)$", rf"\1\ndate-released: {day}", cff, count=1, flags=re.M)
    assert not _release_problems(changelog, cff, printe.__version__)


@pytest.mark.parametrize("date, released, ok", [
    ("unreleased", None, True),
    ("2031-02-03", None, True),
    ("2031-02-03", "2031-02-03", True),
    ("2031-02-03", "'2031-02-03'", True),
    ("unreleased", "2031-02-03", False),
    ("2031-02-03", "2031-02-04", False),
    ("Feb 3, 2031", None, False),
    (None, None, False),
])
def test_release_rule(date, released, ok):
    changelog = (f"# Changelog\n\n## [9.9.9]{f' - {date}' if date else ''}\n\n- a change\n\n"
                 "## [9.9.8] - 2031-01-01\n")
    cff = "cff-version: 1.2.0\nversion: 9.9.9\n" + (f"date-released: {released}\n" if released else "")
    assert (not _release_problems(changelog, cff, "9.9.9")) is ok


def test_release_rule_wants_older_versions_dated_and_the_newest_the_packages():
    cff = "version: 9.9.9\n"
    assert _release_problems("## [9.9.9] - unreleased\n## [9.9.8] - unreleased\n", cff, "9.9.9")
    assert _release_problems("## [9.9.8] - 2031-01-01\n", cff, "9.9.9")
    assert _release_problems("## [9.9.9] - unreleased\n", "version: 9.9.8\n", "9.9.9")


def test_citation_cff_names_the_published_paper_and_the_readme_cites_it():
    cff = CFF.read_text()
    assert re.search(r"^license: GPL-3.0-or-later$", cff, re.M)
    paper = cff.split("preferred-citation:", 1)[1]
    doi = re.search(r"^\s+doi: (10\.\S+)$", paper, re.M).group(1)
    assert re.search(r"^\s+volume: \d+$", paper, re.M)
    assert re.search(r"^\s+start: \d+$", paper, re.M)
    citation = README.read_text().split("\n## Citation", 1)[1].split("\n## ", 1)[0]
    assert f"https://doi.org/{doi}" in citation


# --- test fixtures -----------------------------------------------------------------------

def test_fixture_readme_matches_the_fixtures():
    data = ROOT / "tests" / "data"
    text = _flat(data / "README.md")
    heads = [h for h in (data / "tiny_TE.lib").read_text().splitlines() if h.startswith(">")]
    n_ltr = sum("~LTRlen:" in h for h in heads)
    cutpaste = [r for r in (data / "tiny_ratios.tsv").read_text().splitlines()
                if not r.startswith("#") and r.split()[4:5] == ["cutpaste"]]
    assert re.search(rf"\b{len(heads)} TE sequences", text)
    assert re.search(rf"\b{n_ltr} LTR-RTs", text)
    assert re.search(rf"\b{len(heads) - n_ltr} other elements", text)
    assert re.search(rf"\b{len(cutpaste)} families flagged `cutpaste`", text)
    assert f"random.sample(ltr, {n_ltr}) + random.sample(non, {len(heads) - n_ltr})" in text
    listed = [p.name for p in data.iterdir() if p.name != "README.md" and p.name[0] not in "._"]
    missing = [n for n in listed if f"`{n}" not in text]
    assert not missing, f"tests/data/README.md does not list {missing}"
