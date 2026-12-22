#!/usr/bin/env python3
"""Sequences of one locus for the alignment: the references of one source and the target, turned like the target.

Outputs: <locus>.set.fa
         <locus>.outgroup.txt   IDs of the outgroup sequences, comma-separated; empty if there are none
"""
import argparse
import csv
import sys

KMER = 8
COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVN-", "TGCAYRMKSWVHDBN-")

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--locus", required=True)
parser.add_argument("--refs", required=True, help="reference FASTA of the locus")
parser.add_argument("--target", required=True, help="target FASTA of the locus")
parser.add_argument("--meta", required=True, help="references.tsv")
parser.add_argument("--source", default="Hellberg2016")
parser.add_argument("--outgroup", default="lichen,randalli", help="outgroup species, comma-separated")
args = parser.parse_args()


def read_fasta(path):
    """[(name, sequence)]"""
    records = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                records.append((line[1:].split()[0], []))
            elif records:
                records[-1][1].append(line.upper())
    return [(name, "".join(parts)) for name, parts in records]


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def kmers(seq):
    return {seq[i:i + KMER] for i in range(len(seq) - KMER + 1)}


with open(args.meta) as fh:
    meta = {row["id"]: row for row in csv.DictReader(fh, delimiter="\t")}
references = [(name, seq) for name, seq in read_fasta(args.refs) if meta.get(name, {}).get("source") == args.source]
target = read_fasta(args.target)
if not references:
    sys.exit(f"{args.locus}: no {args.source} sequences")

# ---- a sequence is turned if its reverse complement shares more k-mers with the target

target_kmers = kmers(target[0][1])
n_turned = 0
with open(f"{args.locus}.set.fa", "w") as out:
    for name, seq in references + target:
        turned = reverse_complement(seq)
        if len(kmers(turned) & target_kmers) > len(kmers(seq) & target_kmers):
            seq = turned
            n_turned += 1
        out.write(f">{name}\n{seq}\n")

# ---- outgroup sequences

outgroup_species = set(args.outgroup.split(","))
outgroup = [name for name, _seq in references if meta[name]["species"] in outgroup_species]
with open(f"{args.locus}.outgroup.txt", "w") as out:
    out.write(",".join(outgroup))
print(f"{args.locus}: {len(references)} {args.source} sequences + {len(target)} target; "
      f"{n_turned} reverse-complemented; outgroup {len(outgroup)}", file=sys.stderr)
