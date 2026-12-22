#!/usr/bin/env python3
"""Sites where the two parents carry different alleles, inside the callable regions of both.

Output (gzipped): chrom, pos, ref, p1 (parent1 allele), p2 (parent2 allele).
"""
import argparse
import gzip
import sys

import pysam
from common import contains, load_callable, load_snv, parents, read_references

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--references", required=True)
parser.add_argument("--aln_dir", required=True, help="folder with <name>.vcf.gz and <name>.callable.bed")
parser.add_argument("--target", required=True, help="target FASTA (indexed)")
parser.add_argument("--out", required=True)
args = parser.parse_args()

parent1, parent2 = parents(read_references(args.references))
print(f"parent1={parent1} parent2={parent2}", file=sys.stderr)
callable1 = load_callable(f"{args.aln_dir}/{parent1}.callable.bed")
callable2 = load_callable(f"{args.aln_dir}/{parent2}.callable.bed")
snvs1 = load_snv(f"{args.aln_dir}/{parent1}.vcf.gz")
snvs2 = load_snv(f"{args.aln_dir}/{parent2}.vcf.gz")
genome = pysam.FastaFile(args.target)

n_sites = 0
with gzip.open(args.out, "wt") as out:
    out.write("chrom\tpos\tref\tp1\tp2\n")
    for chrom in sorted(set(callable1) & set(callable2)):
        chrom_snvs1, chrom_snvs2 = snvs1.get(chrom, {}), snvs2.get(chrom, {})
        for pos in sorted(set(chrom_snvs1) | set(chrom_snvs2)):
            if not (contains(callable1[chrom], pos - 1) and contains(callable2[chrom], pos - 1)):
                continue
            ref = genome.fetch(chrom, pos - 1, pos).upper()
            if ref not in "ACGT":
                continue
            # callable without an SNV = reference base
            allele1, allele2 = chrom_snvs1.get(pos, ref), chrom_snvs2.get(pos, ref)
            if allele1 != allele2:
                out.write(f"{chrom}\t{pos}\t{ref}\t{allele1}\t{allele2}\n")
                n_sites += 1
print(f"diagnostic sites: {n_sites}", file=sys.stderr)
