"""Reference simulator that knows the true history of every BED feature.

Used by the te_classify and TE_exciser tests. Every feature records the true element it
belongs to (cid) and the element ID PrinTE writes for it (eid, e<G>.<K>): features present
before the first step get G = 0 and K = their coordinate order; a TE inserted in step G
gets K = its insertion order on its chromosome in that step; the pieces of a cut element
keep its eid.

Insertions name features exactly as nest_inserter does. A deletion step applies the
element-ID deletion model to the true structure:
  * a full deletion removes exactly [start, end); a selected intact LTR-RT can become a
    solo of its first LTRlen bases instead (its base gets _SOLO);
  * an element that loses a piece has its surviving pieces marked _FRAG;
  * consecutive pieces of one element with every row between them deleted join into one
    row (the removed TEs' TSD copies stay between them as scars).
Which rows are pieces of one element, which pieces join, the categories, coordinates and
bases come from the true history alone. Names after a join follow te_classify's naming
functions (join_names, strip_own_cuts, mark_frag), which only keep names readable.
Truth: a gene is disrupted when it has two or more pieces; a TE is a fragment when its
name says _FRAG or it has two or more pieces.
"""
import random
import re
from collections import Counter

from printe import te_classify as tc

COMP = str.maketrans("ACGT", "TGCA")
_LTRLEN = re.compile(r"~LTRlen:(\d+)")
C = tc.Category


def revcomp(s):
    return s.translate(COMP)[::-1]


def base_of(name):
    return name.split(";")[0]


def is_gene(name):
    return "#" not in base_of(name)


def is_frag(name):
    return base_of(name).partition("#")[0].endswith("_FRAG")


def is_solo(name):
    return base_of(name).endswith("_SOLO")


def ltr_len(name):
    m = _LTRLEN.search(base_of(name))
    return int(m.group(1)) if m else None


def te_class(name):
    base = base_of(name)
    return base.partition("#")[2].split("/")[0] if "#" in base else None


class Truth:
    def __init__(self, rng, lib, tsd_len, chroms):
        self.rng = rng
        self.lib = lib                    # header -> sequence
        self.tsd_len = tsd_len            # header -> callable(rng) -> int
        self.seq = {}
        self.feats = {}                   # chrom -> list of records (sorted by start)
        self.copies = {}                  # cid -> {"gene", "pieces", "chrom"}
        self.next_id = 0
        self.gen = 1                      # generation of the current step
        self.order = Counter()            # insertions per chromosome in the current step
        for c, length in chroms.items():
            self.seq[c] = "".join(rng.choice("ACGT") for _ in range(length))
            self.feats[c] = []

    def _new_id(self):
        self.next_id += 1
        return self.next_id

    def add_gene(self, chrom, name, start, end, strand):
        cid = self._new_id()
        rec = dict(chrom=chrom, start=start, end=end, name=name, tsd="NA", strand=strand,
                   cid=cid, pid=self._new_id(), eid=None)
        self.copies[cid] = dict(gene=True, pieces=[rec], chrom=chrom)
        self.feats[chrom].append(rec)
        self.feats[chrom].sort(key=lambda r: r["start"])

    def burnin_ids(self):
        """Element IDs of the features present before the first step: e0.<coordinate order>."""
        for fl in self.feats.values():
            ids = {}
            for r in fl:
                ids.setdefault(r["cid"], f"e0.{len(ids)}")
                r["eid"] = ids[r["cid"]]

    def start_step(self, gen):
        self.gen = gen
        self.order = Counter()

    # ---- insertion (nest_inserter naming) ------------------------------------------
    def insert(self, chrom, header, pos, strand):
        seq = self.seq[chrom]
        t = min(self.tsd_len[header](self.rng), pos)
        tsd = seq[pos - t:pos] if t else "NA"
        te = self.lib[header] if strand == "+" else revcomp(self.lib[header])
        shift = len(te) + t
        self.seq[chrom] = seq[:pos] + te + (tsd if t else "") + seq[pos:]
        host = [r for r in self.feats[chrom] if r["start"] < pos < r["end"]]
        out = []
        for r in self.feats[chrom]:
            if r in host:
                continue
            if r["start"] >= pos:
                r["start"] += shift
                r["end"] += shift
            out.append(r)
        cid = self._new_id()
        new = dict(chrom=chrom, start=pos, end=pos + len(te), name=header, tsd=tsd, strand=strand,
                   cid=cid, pid=self._new_id(), eid=f"e{self.gen}.{self.order[chrom]}")
        self.order[chrom] += 1
        self.copies[cid] = dict(gene=False, pieces=[new], chrom=chrom)
        for h in host:
            cut = h["name"] + ";CUT_BY:" + header
            left = dict(h, end=pos, name=cut, pid=self._new_id())
            right = dict(h, start=pos + shift, end=h["end"] + shift, name=cut, pid=self._new_id())
            out += [left, right]
            new["name"] += ";NESTED_IN:" + h["name"]
            copy = self.copies[h["cid"]]
            i = copy["pieces"].index(h)
            copy["pieces"][i:i + 1] = [left, right]
        out.append(new)
        out.sort(key=lambda r: r["start"])
        self.feats[chrom] = out
        return new

    # ---- truth --------------------------------------------------------------------
    def category(self, rec):
        npieces = len(self.copies[rec["cid"]]["pieces"])
        if is_gene(rec["name"]):
            return C.GENE_DISRUPTED if npieces > 1 else C.GENE
        if is_frag(rec["name"]) or npieces > 1:
            return C.FRAGMENT
        return C.SOLO if is_solo(rec["name"]) else C.INTACT

    def features(self, chrom=None):
        chroms = [chrom] if chrom else sorted(self.feats)
        return [r for c in chroms for r in self.feats[c]]

    def bed_features(self, chrom=None, eids=True):
        """te_classify Features of the current BED (eids=False: a legacy BED without IDs)."""
        return [tc.Feature(r["chrom"], r["start"], r["end"], r["name"], r["tsd"], r["strand"],
                           eid=r["eid"] if eids else None)
                for r in self.features(chrom)]

    # ---- one deletion step (all deletions at once) ----------------------------------
    def delete(self, chrom, dels, solos):
        """dels, solos: sets of pids on chrom."""
        feats = self.feats[chrom]
        cuts = []
        for r in feats:
            if r["pid"] in solos:
                cuts.append((r["start"] + ltr_len(r["name"]), r["end"]))
            elif r["pid"] in dels:
                cuts.append((r["start"], r["end"]))
        cuts.sort()
        s = self.seq[chrom]
        parts, prev = [], 0
        for a, b in cuts:
            assert prev <= a < b <= len(s)
            parts.append(s[prev:a])
            prev = b
        parts.append(s[prev:])
        self.seq[chrom] = "".join(parts)

        def shift(x):
            return x - sum(b - a for a, b in cuts if b <= x)
        kept = []
        for r in feats:
            if r["pid"] in dels:
                continue
            if r["pid"] in solos:
                base, sep, tail = r["name"].partition(";")
                r["name"] = base + "_SOLO" + sep + tail
                r["end"] = r["start"] + ltr_len(base)
            r["start"], r["end"] = shift(r["start"]), shift(r["end"])
            kept.append(r)
        copies = sorted((cp for cp in self.copies.values() if cp["chrom"] == chrom and cp["pieces"]),
                        key=lambda cp: cp["pieces"][0]["pid"])
        for copy in copies:
            ps = [p for p in copy["pieces"] if p["pid"] not in dels]
            if len(ps) < len(copy["pieces"]) and not copy["gene"]:
                for p in ps:
                    p["name"] = tc.mark_frag(p["name"])
            copy["pieces"] = ps
        # consecutive pieces with no surviving row between them join, left to right
        index = {r["pid"]: k for k, r in enumerate(kept)}
        gone = set()
        for copy in copies:
            ps = copy["pieces"]
            if len(ps) < 2:
                continue
            out, joined, last = [ps[0]], False, index[ps[0]["pid"]]
            for n in ps[1:]:
                k = index[n["pid"]]
                if k == last + 1:                     # no surviving row between them
                    p = out[-1]
                    p["name"] = tc.join_names(p["name"], n["name"])
                    p["end"] = n["end"]
                    gone.add(n["pid"])
                    joined = True
                else:
                    out.append(n)
                last = k
            copy["pieces"] = out
            if joined and len(out) == 1 and not is_frag(out[0]["name"]):
                out[0]["name"] = tc.strip_own_cuts(out[0]["name"])
        self.feats[chrom] = [r for r in kept if r["pid"] not in gone]


TSD = {
    "HelA#DNA/Helitron": lambda r: 0,
    "HelB#DNA/Helitron": lambda r: 0,
    "LtrA#LTR/Copia~LTRlen:12": lambda r: 5,
    "LtrB#LTR/Gypsy~LTRlen:15": lambda r: 5,
    "Dta#DNA/DTA": lambda r: r.randint(5, 8),
}
LENGTHS = {"HelA#DNA/Helitron": 60, "HelB#DNA/Helitron": 45, "LtrA#LTR/Copia~LTRlen:12": 50,
           "LtrB#LTR/Gypsy~LTRlen:15": 70, "Dta#DNA/DTA": 40}


def new_truth(seed, chroms=("chr1", "chr2")):
    """Chromosomes of 400 and 300 bp (then 300 bp each) with a gene or two each."""
    rng = random.Random(seed)
    lib = {h: "".join(rng.choice("ACGT") for _ in range(n)) for h, n in LENGTHS.items()}
    t = Truth(rng, lib, TSD, {c: (400 if k == 0 else 300) for k, c in enumerate(chroms)})
    g = 0
    for k, c in enumerate(chroms):
        spots = [(50, 130), (250, 330)] if k == 0 else [(100, 180)]
        for s, e in spots:
            g += 1
            t.add_gene(c, f"gene{g}", s, e, "+-"[g % 2])
    t.burnin_ids()
    return t


def grow(t, chrom, n, boundary=0.3):
    """n insertions of random library TEs, a share of them at feature boundaries."""
    rng, headers = t.rng, sorted(LENGTHS)
    for _ in range(n):
        fl = t.feats[chrom]
        if fl and rng.random() < boundary:
            r = rng.choice(fl)
            pos = rng.choice((r["start"], r["end"]))
        else:
            pos = rng.randint(0, len(t.seq[chrom]))
        t.insert(chrom, rng.choice(headers), pos, rng.choice("+-"))


def pick(t, chrom, k):
    """k random TE features of chrom split into (deletions, solos) as pids: an intact
    LTR-RT long enough for a solo becomes one half of the time."""
    rng = t.rng
    tes = [r for r in t.feats[chrom] if not is_gene(r["name"])]
    dels, solos = set(), set()
    for r in rng.sample(tes, min(k, len(tes))):
        L = ltr_len(r["name"])
        if (t.category(r) is C.INTACT and te_class(r["name"]) == "LTR" and L
                and r["end"] - r["start"] >= 2 * L and rng.random() < 0.5):
            solos.add(r["pid"])
        else:
            dels.add(r["pid"])
    return dels, solos


def random_history(seed, rounds, ins_per_round=6, del_per_round=4, boundary=0.3,
                   on_round=None, chroms=("chr1", "chr2")):
    """Grow and prune chromosomes, one step per round (generation round + 1); call
    on_round(truth, round) after every round."""
    t = new_truth(seed, chroms)
    for rnd in range(rounds):
        t.start_step(rnd + 1)
        for chrom in chroms:
            grow(t, chrom, ins_per_round, boundary)
            if del_per_round:
                dels, solos = pick(t, chrom, del_per_round)
                t.delete(chrom, dels, solos)
        if on_round:
            on_round(t, rnd)
    return t
