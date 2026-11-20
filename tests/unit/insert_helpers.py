"""Small inputs and an independent checker for the insertion tests.

The checker reads one nest_inserter step from the outside: the genome and BED before and
after (7 columns: the 7th is the element ID e<G>.<K>), the TE libraries and the "Insertion
on ..." lines of the log. It undoes every logged insertion (each must be a record of the
library its line names: the birth library for lines ending "(born)"), maps every BED feature
after the step back to the feature or the inserted TE its bases came from, replays the logged
insertions on the BED before the step to get every row the BED after it must hold
(coordinates, names with their CUT_BY and NESTED_IN tags, TSDs, strands, element IDs: a
feature keeps its ID, the two pieces of a split feature keep it, and the n TEs inserted on a
chromosome get e<g>.0 .. e<g>.<n-1> in logged order), and reports every way the BED fails to
describe the FASTA. The origins and hosts it finds are the true history of the step.
Standard library only, independent of the inserter's code.
All coordinates are PrinTE BED: 0-based, half-open.
"""
import os
import random
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

SRC = str(Path(__file__).resolve().parents[2] / "src")
COMP = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")
INSERTION = re.compile(r"^Insertion on (\S+): Inserted TE '([^']*)' at position (\d+), "
                       r"strand=([+-]), TSD=(\S+)( \(born\))?$")
EID = re.compile(r"^e(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$")


def revcomp(s):
    return s.translate(COMP)[::-1]


def random_seq(n, rnd, alphabet="ACGT"):
    return "".join(rnd.choice(alphabet) for _ in range(n))


def write_fasta(path, records):
    """records: dict or list of (name, sequence); written as given (no wrapping)."""
    items = records.items() if isinstance(records, dict) else records
    Path(path).write_text("".join(f">{n}\n{s}\n" for n, s in items))
    return path


def write_bed(path, rows):
    Path(path).write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def read_fasta(path, first_word=True):
    """{name: sequence} in file order."""
    out, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0] if first_word else line[1:]
            out[name] = []
        elif name is not None:
            out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def fasta_names(path):
    return [ln[1:].split()[0] for ln in Path(path).read_text().splitlines() if ln.startswith(">")]


def read_rows(path):
    """BED rows as dicts: eid = the 7th column when it is an element ID (else None), extra =
    the columns after it (after the strand when there is no element ID)."""
    rows = []
    for ln, line in enumerate(Path(path).read_text().splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        p = line.split("\t")
        eid = p[6] if len(p) > 6 and EID.match(p[6]) else None
        rows.append(dict(ln=ln, chrom=p[0], start=int(p[1]), end=int(p[2]), name=p[3],
                         tsd=p[4], strand=p[5], eid=eid, extra=p[7:] if eid else p[6:]))
    return rows


def with_eids(rows):
    """Rows (chrom, start, end, name, TSD, strand) with element IDs e0.<K> appended, K the
    coordinate order on each chromosome (every row its own element)."""
    k = Counter()
    out = []
    for r in sorted(rows, key=lambda r: (r[0], r[1], r[2])):
        out.append(tuple(r) + (f"e0.{k[r[0]]}",))
        k[r[0]] += 1
    return out


def check_burnin_eids(path):
    """Problems with a burn-in BED's element IDs: every row must have one, e0.<K> with K the
    row's coordinate order on its chromosome (genes included)."""
    bad, by = [], defaultdict(list)
    for r in read_rows(path):
        by[r["chrom"]].append(r)
        if r["eid"] is None or r["extra"]:
            bad.append(f"line {r['ln']}: expected 7 columns ending in an element ID")
    for c, rows in by.items():
        rows.sort(key=lambda r: (r["start"], r["end"]))
        for k, r in enumerate(rows):
            if r["eid"] != f"e0.{k}":
                bad.append(f"{c} line {r['ln']}: element ID {r['eid']}, expected e0.{k}")
    return bad


def run_module(module, cwd, *args, env=None, check=True):
    e = dict(os.environ, PYTHONPATH=SRC)
    e.update(env or {})
    p = subprocess.run([sys.executable, "-m", module, *map(str, args)], cwd=str(cwd),
                       capture_output=True, text=True, env=e)
    if check:
        assert p.returncode == 0, f"{module} exited {p.returncode}\n{p.stdout[-3000:]}\n{p.stderr[-3000:]}"
    return p


def run_inserter(cwd, *args, **kw):
    """nest_inserter with --generation 1 unless the arguments give one."""
    if "--generation" not in args:
        args += ("--generation", 1)
    return run_module("printe.nest_inserter", cwd, *args, **kw)


def logged_insertions(stdout):
    """{chrom: [dict(header, pos, strand, tsd, born)]} in the order the log gives them."""
    out = defaultdict(list)
    for line in stdout.splitlines():
        m = INSERTION.match(line)
        if m:
            out[m.group(1)].append(dict(header=m.group(2), pos=int(m.group(3)),
                                        strand=m.group(4), tsd=m.group(5), born=bool(m.group(6))))
    return out


def read_records(path):
    """{name: [uppercase sequences]} of a FASTA whose names may repeat."""
    out, name, buf = defaultdict(list), None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                out[name].append("".join(buf).upper())
            name, buf = line[1:].split()[0], []
        elif name is not None:
            buf.append(line.strip())
    if name is not None:
        out[name].append("".join(buf).upper())
    return out


# --------------------------------------------------------------------------------------
# Independent check of one insertion step
# --------------------------------------------------------------------------------------

def check_step(pre_fa, pre_bed, post_fa, post_bed, lib, stdout, hosts=None, birth_lib=None,
               generation=1):
    """Problems found (a list of strings) and the origin of every post-step feature.

    lib: the --TE library; birth_lib: the --birth_lib library, for lines ending "(born)";
    generation: the step's --generation (G of the new TEs' element IDs).
    origin[(chrom, row index in post BED order)] = ("pre", index of the pre-step feature on
    that chromosome, ...) or ("new", index of the insertion on that chromosome, ...).
    hosts, when given a dict, receives for every insertion (chrom, index) the feature it
    landed strictly inside when it happened: ("pre", i), ("new", j) or None."""
    pre_g, post_g = read_fasta(pre_fa), read_fasta(post_fa)
    libs = {False: read_records(lib), True: read_records(birth_lib) if birth_lib else {}}
    pre_rows, post_rows = read_rows(pre_bed), read_rows(post_bed)
    log = logged_insertions(stdout)
    bad = []
    if set(pre_g) != set(post_g):
        bad.append(f"chromosomes changed: {sorted(pre_g)} -> {sorted(post_g)}")
    for c in sorted(set(log) - set(post_g)):
        bad.append(f"{c}: insertions logged on a chromosome missing from the FASTA after the step")
    for r in pre_rows:
        if r["eid"] is None:
            bad.append(f"line {r['ln']} of the BED before the step has no element ID")
            break
    prev = None
    for r in post_rows:
        if r["chrom"] not in post_g or not 0 <= r["start"] < r["end"] <= len(post_g[r["chrom"]]):
            bad.append(f"out of bounds: line {r['ln']}")
        if prev and (r["chrom"], r["start"]) < (prev["chrom"], prev["start"]):
            bad.append(f"unsorted at line {r['ln']}")
        if r["strand"] not in ("+", "-"):
            bad.append(f"strand at line {r['ln']}")
        for t in r["name"].split(";")[1:]:
            if not (t.startswith("CUT_BY:") or t.startswith("NESTED_IN:")):
                bad.append(f"unknown tag {t!r} at line {r['ln']}")
        if r["eid"] is None or r["extra"]:
            bad.append(f"line {r['ln']}: expected 7 columns ending in an element ID")
        prev = r
    by_chrom = defaultdict(list)
    for r in post_rows:
        by_chrom[r["chrom"]].append(r)
    for c, rows in by_chrom.items():
        rows = sorted(rows, key=lambda x: x["start"])
        for a, b in zip(rows, rows[1:]):
            if b["start"] < a["end"]:
                bad.append(f"{c}: lines {a['ln']} and {b['ln']} overlap")

    # 1. undo every insertion, last first: the genome must come back exactly, and each
    #    inserted TE must be a record of its library
    te_len = {}
    for c in post_g:
        s = post_g[c]
        evs = log.get(c, [])
        for idx in range(len(evs) - 1, -1, -1):
            ev = evs[idx]
            if ev["born"] and birth_lib is None:
                bad.append(f"{c}: insertion {idx} is born but no birth library was given")
            p, t = ev["pos"], 0 if ev["tsd"] == "NA" else len(ev["tsd"])
            found = None
            for rec in libs[ev["born"]].get(ev["header"], []):
                te = rec if ev["strand"] == "+" else revcomp(rec)
                if s[p:p + len(te)] == te and (not t or (s[p + len(te):p + len(te) + t] == ev["tsd"]
                                                         and s[p - t:p] == ev["tsd"])):
                    found = te
                    break
            if found is None:
                which = "birth library" if ev["born"] else "TE library"
                bad.append(f"{c}@{p}: insertion {idx} is no record {ev['header']} of the {which} "
                           f"with its TSD {ev['tsd']} duplicated")
                found = (libs[ev["born"]].get(ev["header"]) or [""])[0]
            te_len[(c, idx)] = len(found)
            s = s[:p] + s[p + len(found) + t:]
        if s != pre_g.get(c):
            bad.append(f"{c}: undoing the logged insertions does not give the genome back")

    # 2. map every feature back through the insertions
    pre_by = defaultdict(list)
    for r in pre_rows:
        pre_by[r["chrom"]].append(r)
    origin = {}
    post_index = defaultdict(int)
    for r in post_rows:
        c = r["chrom"]
        k = post_index[c]
        post_index[c] += 1
        if c not in post_g:
            continue
        evs = log.get(c, [])
        s, e, found = r["start"], r["end"], None
        for idx in range(len(evs) - 1, -1, -1):
            ev = evs[idx]
            L = te_len[(c, idx)]
            sh = L + (0 if ev["tsd"] == "NA" else len(ev["tsd"]))
            P = ev["pos"]
            if e <= P:
                continue
            if s >= P + sh:
                s, e = s - sh, e - sh
                continue
            if s >= P and e <= P + L:
                found = ("new", idx, s - P, e - P)
            else:
                bad.append(f"{c} line {r['ln']}: straddles insertion {idx}")
                found = ("bad",)
            break
        if found is None:
            hits = [i for i, q in enumerate(pre_by[c]) if q["start"] <= s and e <= q["end"]]
            if len(hits) != 1:
                bad.append(f"{c} line {r['ln']}: maps to {len(hits)} pre-step features")
                continue
            if post_g[c][r["start"]:r["end"]] != pre_g[c][s:e]:
                bad.append(f"{c} line {r['ln']}: piece sequence differs from the pre-step feature")
            origin[(c, k)] = ("pre", hits[0], s, e)
        elif found[0] == "new":
            origin[(c, k)] = found

    # 3. pieces tile what they came from
    for c in post_g:
        pieces, news = defaultdict(list), defaultdict(list)
        for (cc, _k), o in origin.items():
            if cc != c:
                continue
            (pieces if o[0] == "pre" else news)[o[1]].append((o[2], o[3]))
        for i, q in enumerate(pre_by[c]):
            ps = sorted(pieces.get(i, []))
            tiled = [(q["start"], q["end"])] == _join(ps)
            if not tiled or sum(b - a for a, b in ps) != q["end"] - q["start"]:
                bad.append(f"{c}: pieces {ps} do not tile pre-step feature line {q['ln']}")
        for idx in range(len(log.get(c, []))):
            ps = sorted(news.get(idx, []))
            if _join(ps) != [(0, te_len[(c, idx)])]:
                bad.append(f"{c}: insertion {idx} rows {ps} do not tile the TE")

    # 4. replay the logged insertions on the BED before the step: the BED after it must hold
    #    exactly these rows; a TE splits only a feature it lands strictly inside, whose pieces
    #    get ;CUT_BY:<TE> and keep its element ID; the TE is named <TE>;NESTED_IN:<that
    #    feature's name at that time> and gets e<generation>.<its index on the chromosome>
    for c in sorted(post_g):
        feats = [[q["start"], q["end"], q["name"], q["tsd"], q["strand"], q["eid"], ("pre", i)]
                 for i, q in enumerate(pre_by[c])]
        old = {q["eid"] for q in pre_by[c]}
        for idx, ev in enumerate(log.get(c, [])):
            P, L = ev["pos"], te_len[(c, idx)]
            sh = L + (0 if ev["tsd"] == "NA" else len(ev["tsd"]))
            out, split = [], []
            for f in feats:
                if f[1] <= P:
                    out.append(f)
                elif f[0] >= P:
                    out.append([f[0] + sh, f[1] + sh] + f[2:])
                else:
                    name = f"{f[2]};CUT_BY:{ev['header']}"
                    out += [[f[0], P, name] + f[3:], [P + sh, f[1] + sh, name] + f[3:]]
                    split.append(f)
            eid = f"e{generation}.{idx}"
            if eid in old:
                bad.append(f"{c}: element ID {eid} of insertion {idx} is already in the BED before "
                           f"the step")
            out.append([P, P + L, ev["header"] + "".join(f";NESTED_IN:{f[2]}" for f in split),
                        ev["tsd"], ev["strand"], eid, ("new", idx)])
            if hosts is not None:
                hosts[(c, idx)] = split[0][6] if split else None
            feats = out
        want = sorted(tuple(f[:6]) for f in feats)
        got = sorted((r["start"], r["end"], r["name"], r["tsd"], r["strand"], r["eid"])
                     for r in by_chrom.get(c, []))
        if want != got:
            missing = [w for w in want if w not in set(got)][:3]
            extra = [g for g in got if g not in set(want)][:3]
            bad.append(f"{c}: BED rows differ from the replayed insertions; expected {missing}, "
                       f"found {extra}")
        # no element ID on the rows of two elements: an element is an input element (its
        # input ID) or one TE inserted in the step
        owner = defaultdict(set)
        for (cc, k), o in origin.items():
            if cc == c:
                who = ("pre", pre_by[c][o[1]]["eid"]) if o[0] == "pre" else ("new", o[1])
                owner[by_chrom[c][k]["eid"]].add(who)
        for eid, who in owner.items():
            if len(who) > 1:
                bad.append(f"{c}: element ID {eid} is on the rows of {len(who)} elements")
    return bad, origin


def _join(intervals):
    out = []
    for a, b in intervals:
        if out and out[-1][1] == a:
            out[-1] = (out[-1][0], b)
        else:
            out.append((a, b))
    return out


def true_pieces(origin, prev_ident, step):
    """Identity of every post-step feature from the origins: a pre-step feature keeps the
    identity it had (prev_ident[(chrom, index)]); an inserted TE gets a new one."""
    ident = {}
    for (c, k), o in origin.items():
        ident[(c, k)] = prev_ident[(c, o[1])] if o[0] == "pre" else ("new", step, c, o[1])
    return ident, Counter(ident.values())


def tiny_world(seed, n_chrom=2, length=3000):
    """A small genome with genes and TEs (some Helitrons, so TSD NA), its BED rows with
    element IDs (with_eids) and its library."""
    rnd = random.Random(seed)
    lib = {
        "HelA#DNA/Helitron": random_seq(120, rnd),
        "HelB#DNA/Helitron": random_seq(90, rnd),
        "CopX#LTR/Copia~LTRlen:30": None,
        "GypY#LTR/Gypsy~LTRlen:40": None,
        "MitZ#MITE/DTA": random_seq(60, rnd),
    }
    ltr = random_seq(30, rnd)
    lib["CopX#LTR/Copia~LTRlen:30"] = ltr + random_seq(100, rnd) + ltr
    ltr = random_seq(40, rnd)
    lib["GypY#LTR/Gypsy~LTRlen:40"] = ltr + random_seq(150, rnd) + ltr
    genome, rows = {}, []
    for i in range(1, n_chrom + 1):
        c = f"chr{i}"
        genome[c] = random_seq(length, rnd)
        at = 100
        for g in range(3):
            rows.append((c, at, at + 200, f"gene{i}{g}", "NA", "+"))
            at += 600
        rows.append((c, at, at + 120, "HelA#DNA/Helitron", "NA", "-"))
        rows.append((c, at + 300, at + 430, "CopX#LTR/Copia~LTRlen:30", genome[c][at + 295:at + 300], "+"))
    return genome, with_eids(rows), lib
