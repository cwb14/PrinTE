# Test fixtures

Small synthetic files, about 140 KB in total, so the suite runs in CI without carrying
real genomes. The TE library and the CDS are drawn from the bundled reference libraries.

| file | what it is |
|---|---|
| `tiny_TE.lib` | 21 TE sequences, 35 kb: 9 LTR-RTs carrying `~LTRlen:` tags and 12 other elements, drawn from a mix of superfamilies so no `tiny_ratios.tsv` row goes unexercised. |
| `tiny_cds.fa` | 100 CDS, 300-1200 bp each, from TAIR10. |
| `tiny_ratios.tsv` | Weights covering exactly the superfamilies present in `tiny_TE.lib`, with 4 families flagged `cutpaste` so the Type 2 path is exercised. |
| `sample.gff` | Five hand-written TEgenomeSimulator-style records for the `gff_to_bed` converter, including two partial elements and both `TSD_5`/`TSD_3` cases. |
| `tegs_sample.gff` | Six records modeled on a real TEgenomeSimulator GFF (`ID=<family>#<class>/<superfamily>_TE<n>`, `Name=TE<n>`, no TSD attributes), with one TE split in two by a nested insertion (`Cut_by`, `Nest_in`), for the coordinate and element-ID tests of `gff_to_bed`. |
| `track1/` | Five small Track 1 tables for a five-species Arabidopsis-family tree (node 6 is the Chis-Atha ancestor): the two `ancestral_reconstruction_gs.R` size tables, the node map and node-6 age bins of `ancestral_reconstruction_ltr_age.R`, and the `-mb` bins file, for the `printe-track1` tests. |

## Rebuilding them

`tiny_TE.lib` and `tiny_cds.fa` are subsets of the shipped libraries. To build a TE library
like it (the draw depends on the `lib_clean.fa` your PrinTE writes, so it need not match the
shipped file base for base):

```bash
# Build a cleaned library once, which is what PrinTE writes as lib_clean.fa
printe --burnin_only -sz 200kb -cn 1 -P 4 -itp 10 -t 4 -s 1

python - <<'PY'
import random, re
random.seed(11)

def read_fa(path):
    recs, hdr, seq = [], None, []
    for line in open(path):
        if line.startswith('>'):
            if hdr: recs.append((hdr, ''.join(seq)))
            hdr, seq = line.strip(), []
        else: seq.append(line.strip())
    if hdr: recs.append((hdr, ''.join(seq)))
    return recs

lib = read_fa('lib_clean.fa')
ltr = [r for r in lib if 'LTRlen' in r[0] and len(r[1]) <= 4000]
non = [r for r in lib if 'LTRlen' not in r[0] and len(r[1]) <= 2500]
pick = random.sample(ltr, 9) + random.sample(non, 12)
random.shuffle(pick)
with open('tiny_TE.lib', 'w') as o:
    for h, s in pick:
        o.write(h + '\n' + s + '\n')
PY
```

`tiny_ratios.tsv` must then be regenerated to match, or the fixture library will contain
superfamilies with no declared weight. `tests/unit/test_ratios.py` checks exactly that.

`sample.gff` is hand-written; edit it directly. `tegs_sample.gff` and the `track1/` tables are
small enough to edit by hand too.
