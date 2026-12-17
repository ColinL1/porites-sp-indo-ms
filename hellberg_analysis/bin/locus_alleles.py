#!/usr/bin/env python3
"""Target sequences of each locus, in the orientation of its reference sequences.

Nuclear loci: two alleles (<name>_h1, <name>_h2) from the reference span with the phased SNVs of
the target applied (WhatsHap GT a|b); a heterozygous SNV left unphased goes into both alleles as an
IUPAC code. SNVs only: ONT indel calls are not used. Mitochondrial and ITS loci: the assembly
sequence of the span (<name>), no alleles (haploid or multi-copy).

Writes target_<locus>.fa per locus and alleles.tsv (one row per locus).
"""
import argparse, collections, csv
import pysam

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--beds", nargs="+", required=True, help="<locus>.bed from locate_locus.py")
ap.add_argument("--loci", required=True)
ap.add_argument("--fasta", required=True)
ap.add_argument("--vcf", required=True, help="phased SNVs of the target (bgzipped)")
ap.add_argument("--name", required=True)
a = ap.parse_args()

IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GT"): "K", frozenset("AC"): "M",
         frozenset("CG"): "S", frozenset("AT"): "W"}
COMP = str.maketrans("ACGTRYKMSWN", "TGCAYRMKSWN")
with open(a.loci) as fh:
    kind = {r["locus"]: r["kind"] for r in csv.DictReader(fh, delimiter="\t")}
fa = pysam.FastaFile(a.fasta)
vcf = pysam.VariantFile(a.vcf)
rows = []
for bed in a.beds:
    with open(bed) as fh:
        chrom, s0, e, locus, _score, strand = fh.readline().split()[:6]
    s0, e = int(s0), int(e)
    ref = list(fa.fetch(chrom, s0, e).upper())
    h1, h2 = ref[:], ref[:]
    n = collections.Counter()
    if kind[locus] == "nuclear" and chrom in vcf.header.contigs:
        for r in vcf.fetch(chrom, s0, e):
            if len(r.ref) != 1 or not r.alts or len(r.alts) != 1 or len(r.alts[0]) != 1:
                continue
            smp = r.samples[0]
            gt, phased = smp.get("GT"), smp.phased
            if gt is None or None in gt:
                continue
            i = r.pos - 1 - s0
            al = [r.ref.upper(), r.alts[0].upper()]
            if gt[0] == gt[1]:
                h1[i] = h2[i] = al[gt[0]]; n["hom_alt"] += gt[0] == 1
            elif phased:
                h1[i], h2[i] = al[gt[0]], al[gt[1]]; n["het_phased"] += 1
            else:
                h1[i] = h2[i] = IUPAC[frozenset(al)]; n["het_unphased"] += 1
        ps = {r.samples[0].get("PS") for r in vcf.fetch(chrom, s0, e) if r.samples[0].phased}
        n["phase_sets"] = len(ps - {None})
    seqs = [("".join(h1), f"{a.name}_h1"), ("".join(h2), f"{a.name}_h2")] if kind[locus] == "nuclear" \
        else [("".join(ref), a.name)]
    with open(f"target_{locus}.fa", "w") as fh:
        for s, sid in seqs:
            if strand == "-":
                s = s.translate(COMP)[::-1]
            fh.write(f">{sid}\n{s}\n")
    rows.append(dict(locus=locus, kind=kind[locus], region=f"{chrom}:{s0 + 1}-{e}({strand})", length=e - s0,
                     het_phased=n["het_phased"], het_unphased=n["het_unphased"], hom_alt=n["hom_alt"],
                     phase_sets=n["phase_sets"],
                     note="" if kind[locus] == "nuclear" else "assembly sequence only (no alleles)"))
with open("alleles.tsv", "w") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(sorted(rows, key=lambda r: r["locus"]))
