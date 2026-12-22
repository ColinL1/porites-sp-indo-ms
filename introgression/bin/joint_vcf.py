#!/usr/bin/env python3
"""Joint VCF of biallelic SNPs of the target and the references, in target coordinates.

Genotypes:
  references  1/1 = carries the alternative base, 0/0 = callable without SNV, ./. = not callable or another base
  target      0/1 or 1/1 = PASS SNV of Clair3, 0/0 = reference call with GQ >= 8, ./. = otherwise
Sites with more than one alternative base and sites without variation among the called samples are left out.

Sets:
  quartet     parent1, parent2, target, outgroups; the first three and at least one outgroup called
  panel       target and all references; at least 4 samples called
"""
import argparse
import collections
import sys

import pysam
from common import by_role, contains, load_callable, load_snv, read_references

MIN_GQ = 8
MISSING = "./."

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--set", choices=["quartet", "panel"], required=True)
parser.add_argument("--references", required=True)
parser.add_argument("--aln_dir", required=True)
parser.add_argument("--clair3_vcf", required=True, help="Clair3 pileup.vcf.gz of the target")
parser.add_argument("--target", required=True, help="target FASTA (indexed)")
parser.add_argument("--target_name", required=True)
parser.add_argument("--out", required=True, help="uncompressed VCF")
args = parser.parse_args()

target = args.target_name
rows = read_references(args.references)
if args.set == "quartet":
    samples = by_role(rows, "parent1") + by_role(rows, "parent2") + [target] + by_role(rows, "outgroup")
else:
    samples = [target] + [row["name"] for row in rows]
references = [s for s in samples if s != target]

# ---- calls of the references and of the target

reference_snvs, reference_callable = {}, {}
for name in references:
    reference_snvs[name] = load_snv(f"{args.aln_dir}/{name}.vcf.gz")
    reference_callable[name] = load_callable(f"{args.aln_dir}/{name}.callable.bed")
    print(f"  {name}: {sum(map(len, reference_snvs[name].values()))} SNV", file=sys.stderr)

target_snvs = collections.defaultdict(dict)        # chrom -> pos -> (alternative base, genotype)
target_reference = collections.defaultdict(set)    # chrom -> positions with a confident reference call
for record in pysam.VariantFile(args.clair3_vcf):
    call = record.samples[0]
    filters = list(record.filter)
    is_snv = record.alts and len(record.alts) == 1 and len(record.ref) == len(record.alts[0]) == 1
    if filters == ["PASS"] and is_snv:
        genotype = {(0, 1): "0/1", (1, 0): "0/1", (1, 1): "1/1"}.get(call.get("GT"))
        if genotype:
            target_snvs[record.chrom][record.pos] = (record.alts[0].upper(), genotype)
    elif "RefCall" in filters and (call.get("GQ") or 0) >= MIN_GQ:
        target_reference[record.chrom].add(record.pos)
print(f"  {target}: {sum(map(len, target_snvs.values()))} SNV, "
      f"{sum(map(len, target_reference.values()))} confident reference", file=sys.stderr)


# ---- genotypes

def target_genotype(chrom, pos, alt):
    snv = target_snvs.get(chrom, {}).get(pos)
    if snv:
        return snv[1] if snv[0] == alt else MISSING
    return "0/0" if pos in target_reference.get(chrom, ()) else MISSING


def reference_genotype(name, chrom, pos, alt):
    base = reference_snvs[name].get(chrom, {}).get(pos)
    if base is not None:
        return "1/1" if base == alt else MISSING
    return "0/0" if contains(reference_callable[name].get(chrom, []), pos - 1) else MISSING


def alternative_bases(chrom, pos):
    bases = {reference_snvs[name][chrom][pos] for name in references if pos in reference_snvs[name].get(chrom, {})}
    if pos in target_snvs.get(chrom, {}):
        bases.add(target_snvs[chrom][pos][0])
    return bases


def keep_site(genotypes):
    called = [g != MISSING for g in genotypes]
    if len(set(genotypes) - {MISSING}) <= 1:
        return False
    if args.set == "quartet":
        return all(called[:3]) and any(called[3:])
    return sum(called) >= 4


# ---- output

genome = pysam.FastaFile(args.target)
n_sites = 0
with open(args.out, "w") as out:
    out.write("##fileformat=VCFv4.2\n")
    for chrom, length in zip(genome.references, genome.lengths):
        out.write(f"##contig=<ID={chrom},length={length}>\n")
    out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
    for chrom in genome.references:
        positions = set(target_snvs.get(chrom, {}))
        for name in references:
            positions |= set(reference_snvs[name].get(chrom, {}))
        for pos in sorted(positions):
            alts = alternative_bases(chrom, pos)
            if len(alts) != 1:
                continue
            alt = alts.pop()
            ref = genome.fetch(chrom, pos - 1, pos).upper()
            if ref not in "ACGT" or ref == alt:
                continue
            genotypes = [target_genotype(chrom, pos, alt) if s == target else reference_genotype(s, chrom, pos, alt)
                         for s in samples]
            if keep_site(genotypes):
                out.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\tGT\t" + "\t".join(genotypes) + "\n")
                n_sites += 1
print(f"wrote {n_sites} sites ({args.set}: {', '.join(samples)}) -> {args.out}", file=sys.stderr)
