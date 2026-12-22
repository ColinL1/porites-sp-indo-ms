#!/usr/bin/env python3
"""HyDe hybridization test of the target between the parent1 and parent2 species, one run per other species as outgroup.

Sites used: target and all parent2-species samples called, at least 2 parent1-species samples called (or the only
one), and at least 1 outgroup sample called; every n-th site is kept, n = sites // 200,000.

Outputs: seqs.txt, map.txt, hyde_<species>-out.txt, hyde_<species>-out-filtered.txt, hyde_summary.tsv
"""
import argparse
import os
import subprocess
import sys

import pysam
from common import read_references

THIN_TO = 200_000
IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("AC"): "M",
         frozenset("GT"): "K", frozenset("AT"): "W", frozenset("CG"): "S"}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--vcf", required=True, help="panel VCF (bgzipped)")
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
parser.add_argument("--outdir", required=True)
args = parser.parse_args()

target = args.target_name
outdir = os.path.abspath(args.outdir)
references = read_references(args.references)
species = {target: target, **{row["name"]: row["species"] for row in references}}
samples = list(species)

species1 = next(row["species"] for row in references if row["role"] == "parent1")
species2 = next(row["species"] for row in references if row["role"] == "parent2")
outgroup_species = {row["species"] for row in references if row["role"] == "outgroup"}
samples1 = [s for s in samples if species[s] == species1]
samples2 = [s for s in samples if species[s] == species2]
outgroup_samples = [s for s in samples if species[s] in outgroup_species]


def genotype_base(genotype, ref, alt):
    """Base of a genotype; heterozygous = IUPAC code, missing = N."""
    if genotype is None or genotype[0] is None:
        return "N"
    if genotype[0] == genotype[1]:
        return ref if genotype[0] == 0 else alt
    return IUPAC[frozenset(ref + alt)]


def keep_site(bases):
    def n_called(names):
        return sum(bases[s] != "N" for s in names)
    return (n_called([target] + samples2) == 1 + len(samples2)
            and n_called(samples1) >= min(2, len(samples1))
            and n_called(outgroup_samples) >= 1)


# ---- sequences

sites = []
for record in pysam.VariantFile(args.vcf):
    if record.alts is None or len(record.alts) != 1:
        continue
    ref, alt = record.ref.upper(), record.alts[0].upper()
    if ref not in "ACGT" or alt not in "ACGT":
        continue
    bases = {s: genotype_base(record.samples[s]["GT"], ref, alt) for s in samples}
    if keep_site(bases):
        sites.append([bases[s] for s in samples])
thinned = sites[::max(1, len(sites) // THIN_TO)]
print(f"{len(sites)} sites, {len(thinned)} after thinning", file=sys.stderr)

with open(f"{outdir}/seqs.txt", "w") as out:
    for i, sample in enumerate(samples):
        out.write(sample + "\t" + "".join(site[i] for site in thinned) + "\n")
with open(f"{outdir}/map.txt", "w") as out:
    for sample in samples:
        out.write(f"{sample}\t{species[sample]}\n")

# ---- one HyDe run per outgroup species

summary = []
for outgroup in dict.fromkeys(s for s in species.values() if s not in (target, species1, species2)):
    prefix = f"{outdir}/hyde_{outgroup}"
    command = ["run_hyde.py", "-i", f"{outdir}/seqs.txt", "-m", f"{outdir}/map.txt", "-o", outgroup,
               "-n", str(len(samples)), "-t", str(len(set(species.values()))), "-s", str(len(thinned)),
               "--prefix", prefix]
    print(">>", " ".join(command), file=sys.stderr)
    run = subprocess.run(command, capture_output=True, text=True, cwd=outdir)
    sys.stderr.write(run.stdout[-2000:] + run.stderr[-2000:])
    with open(f"{prefix}-out.txt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            if row["Hybrid"] == target and {row["P1"], row["P2"]} == {species1, species2}:
                summary.append([outgroup] + [row[c] for c in ("P1", "Hybrid", "P2", "Zscore", "Pvalue", "Gamma")])

with open(f"{outdir}/hyde_summary.tsv", "w") as out:
    out.write("outgroup\tP1\tHybrid\tP2\tZscore\tPvalue\tGamma\n")
    for row in summary:
        out.write("\t".join(row) + "\n")
with open(f"{outdir}/hyde_summary.tsv") as handle:
    print(handle.read())
