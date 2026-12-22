#!/usr/bin/env python3
"""Neighbour-joining trees of non-overlapping SNP windows, for parent1, parent2, the target and one outgroup.

The target is split into two pseudo-haplotypes, with heterozygous sites assigned at random (seed 1). Windows with
tied joins get one tree per topology; twisst_average.py gives these equal weight.

Outputs: <prefix>_trees.nwk, <prefix>_tree_window.txt (window number of each tree), <prefix>_windows.tsv,
<prefix>_groups.tsv
"""
import argparse
import collections
import gzip
import random

from common import nj_all, p_distances, parents, read_references

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--geno", required=True)
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
parser.add_argument("--outgroup", required=True)
parser.add_argument("--window", type=int, default=50, help="SNPs per window")
parser.add_argument("--prefix", required=True)
args = parser.parse_args()
random.seed(1)

target, outgroup, size = args.target_name, args.outgroup, args.window
parent1, parent2 = parents(read_references(args.references))
haplotype_a, haplotype_b = f"{target}_a", f"{target}_b"
taxa = [parent1, parent2, haplotype_a, haplotype_b, outgroup]

# ---- sites called in all four genomes

sites = collections.defaultdict(list)   # chrom -> [(pos, {taxon: base}), ...]
with gzip.open(args.geno, "rt") as handle:
    column = {name: i for i, name in enumerate(next(handle).split())}
    for line in handle:
        fields = line.split()
        bases = {name: fields[column[name]].split("/")[0] for name in (parent1, parent2, outgroup)}
        alleles = fields[column[target]].split("/")
        if "N" in bases.values() or alleles[0] == "N":
            continue
        if alleles[0] != alleles[1] and random.random() < 0.5:
            alleles.reverse()
        bases[haplotype_a], bases[haplotype_b] = alleles
        sites[fields[0]].append((int(fields[1]), bases))

# ---- trees

n_windows = n_trees = 0
with open(f"{args.prefix}_trees.nwk", "w") as trees, \
        open(f"{args.prefix}_tree_window.txt", "w") as tree_windows, \
        open(f"{args.prefix}_windows.tsv", "w") as windows:
    windows.write("chrom\tstart\tend\tn\n")
    for chrom, chrom_sites in sites.items():
        chrom_sites.sort(key=lambda site: site[0])
        for i in range(0, len(chrom_sites) - size + 1, size):
            window = chrom_sites[i:i + size]
            seqs = {taxon: "".join(bases[taxon] for _, bases in window) for taxon in taxa}
            for newick in nj_all(taxa, p_distances(seqs, taxa)):
                trees.write(newick + "\n")
                tree_windows.write(f"{n_windows}\n")
                n_trees += 1
            windows.write(f"{chrom}\t{window[0][0]}\t{window[-1][0]}\t{size}\n")
            n_windows += 1

with open(f"{args.prefix}_groups.tsv", "w") as out:
    for taxon, group in zip(taxa, (parent1, parent2, target, target, outgroup)):
        out.write(f"{taxon}\t{group}\n")
print(f"{outgroup}: {n_windows} windows, {n_trees} trees ({n_trees - n_windows} extra from tied joins)")
