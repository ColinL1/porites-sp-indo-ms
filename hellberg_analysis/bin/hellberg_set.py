#!/usr/bin/env python3
"""One locus of the Hellberg et al. 2016 data set: that study's GenBank sequences plus the target's two alleles,
all turned to the orientation of the target (8-mer overlap with the sequence or its reverse complement), for
PRANK, which cannot reverse sequences itself. IDs stay as in references.tsv (accessions) and the target FASTA.

Writes <locus>.set.fa and <locus>.outgroup.txt (comma-separated IDs of the outgroup species' sequences, for
raxml-ng --outgroup; empty if none of them has this locus).
"""
import argparse, csv, sys

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--locus", required=True)
ap.add_argument("--refs", required=True, help="reference FASTA of the locus")
ap.add_argument("--target", required=True, help="target FASTA of the locus")
ap.add_argument("--meta", required=True, help="references.tsv")
ap.add_argument("--source", default="Hellberg2016")
ap.add_argument("--outgroup", default="lichen,randalli", help="species used as outgroup")
a = ap.parse_args()


def read_fasta(path):
    out, name = [], None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                out.append([name, []])
            elif name:
                out[-1][1].append(line.upper())
    return [(n, "".join(s)) for n, s in out]


comp = str.maketrans("ACGTRYKMSWBDHVN-", "TGCAYRMKSWVHDBN-")
rc = lambda s: s.translate(comp)[::-1]
kmers = lambda s, k=8: {s[i:i + k] for i in range(len(s) - k + 1)}

with open(a.meta) as fh:
    meta = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t")}
refs = [(i, s) for i, s in read_fasta(a.refs) if meta.get(i, {}).get("source") == a.source]
target = read_fasta(a.target)
if not refs:
    sys.exit(f"{a.locus}: no {a.source} sequences")

guide = kmers(target[0][1])
flipped = 0
with open(f"{a.locus}.set.fa", "w") as fh:
    for sid, seq in refs + target:
        if len(kmers(rc(seq)) & guide) > len(kmers(seq) & guide):
            seq, flipped = rc(seq), flipped + 1
        fh.write(f">{sid}\n{seq}\n")
out_sp = set(a.outgroup.split(","))
og = [i for i, _ in refs if meta[i]["species"] in out_sp]
with open(f"{a.locus}.outgroup.txt", "w") as fh:
    fh.write(",".join(og))
print(f"{a.locus}: {len(refs)} {a.source} sequences + {len(target)} target; {flipped} reverse-complemented; "
      f"outgroup {len(og)}", file=sys.stderr)
