#!/usr/bin/env python3
"""Sequences of the target per locus, in the orientation of the reference sequences.

nuclear loci:  two alleles (<name>_h1, <name>_h2), the assembly with the phased SNVs applied; an unphased heterozygous
               SNV is an IUPAC code in both. Indels are not applied.
other loci:    the assembly sequence (<name>)

Outputs: target_<locus>.fa
         alleles.tsv   one row per locus
"""
import argparse
import collections
import csv

import pysam

IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GT"): "K", frozenset("AC"): "M",
         frozenset("CG"): "S", frozenset("AT"): "W"}
COMPLEMENT = str.maketrans("ACGTRYKMSWN", "TGCAYRMKSWN")

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--beds", nargs="+", required=True, help="<locus>.bed of locate_locus.py")
parser.add_argument("--loci", required=True, help="table with the kind of every locus")
parser.add_argument("--fasta", required=True, help="target FASTA")
parser.add_argument("--vcf", required=True, help="phased SNVs of the target")
parser.add_argument("--name", required=True, help="name of the target")
args = parser.parse_args()

with open(args.loci) as fh:
    kind_of = {row["locus"]: row["kind"] for row in csv.DictReader(fh, delimiter="\t")}
target = pysam.FastaFile(args.fasta)
vcf = pysam.VariantFile(args.vcf)


def is_biallelic_snv(record):
    return len(record.ref) == 1 and record.alts and len(record.alts) == 1 and len(record.alts[0]) == 1


def phased_alleles(sequence, chrom, start, end):
    """Two copies of the sequence with the SNVs applied, and the number of SNVs per type."""
    hap1, hap2 = list(sequence), list(sequence)
    counts = collections.Counter()
    phase_sets = set()
    if chrom not in vcf.header.contigs:
        return sequence, sequence, counts

    for record in vcf.fetch(chrom, start, end):
        sample = record.samples[0]
        if sample.phased:
            phase_sets.add(sample.get("PS"))
        genotype = sample.get("GT")
        if not is_biallelic_snv(record) or genotype is None or None in genotype:
            continue
        i = record.pos - 1 - start
        bases = (record.ref.upper(), record.alts[0].upper())
        first, second = genotype
        if first == second:
            hap1[i] = hap2[i] = bases[first]
            counts["hom_alt"] += first == 1
        elif sample.phased:
            hap1[i], hap2[i] = bases[first], bases[second]
            counts["het_phased"] += 1
        else:
            hap1[i] = hap2[i] = IUPAC[frozenset(bases)]
            counts["het_unphased"] += 1
    counts["phase_sets"] = len(phase_sets - {None})
    return "".join(hap1), "".join(hap2), counts


rows = []
for bed in args.beds:
    with open(bed) as fh:
        chrom, start, end, locus, _score, strand = fh.readline().split()[:6]
    start, end = int(start), int(end)
    sequence = target.fetch(chrom, start, end).upper()

    is_nuclear = kind_of[locus] == "nuclear"
    if is_nuclear:
        hap1, hap2, counts = phased_alleles(sequence, chrom, start, end)
        records = [(f"{args.name}_h1", hap1), (f"{args.name}_h2", hap2)]
    else:
        counts = collections.Counter()
        records = [(args.name, sequence)]

    with open(f"target_{locus}.fa", "w") as out:
        for name, seq in records:
            if strand == "-":
                seq = seq.translate(COMPLEMENT)[::-1]
            out.write(f">{name}\n{seq}\n")
    rows.append({"locus": locus, "kind": kind_of[locus], "region": f"{chrom}:{start + 1}-{end}({strand})",
                 "length": end - start, "het_phased": counts["het_phased"], "het_unphased": counts["het_unphased"],
                 "hom_alt": counts["hom_alt"], "phase_sets": counts["phase_sets"],
                 "note": "" if is_nuclear else "assembly sequence only (no alleles)"})

with open("alleles.tsv", "w") as out:
    writer = csv.DictWriter(out, list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(sorted(rows, key=lambda r: r["locus"]))
