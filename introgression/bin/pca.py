#!/usr/bin/env python3
"""PCA of the filtered panel VCF, and the distance of the target to every species in PC1 to PC4.

Genotypes are allele counts (0, 1, 2); missing genotypes get the mean of the site; sites are standardised.

Outputs: pca.tsv, pca.png, pca_distances.txt
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pysam
from common import read_references

DISTANCE_PCS = 4

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--vcf", required=True, help="filtered panel VCF")
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
parser.add_argument("--outdir", required=True)
args = parser.parse_args()

target = args.target_name
references = read_references(args.references)
species_of = {target: target, **{row["name"]: row["species"] for row in references}}
parent1_species = next(row["species"] for row in references if row["role"] == "parent1")


def allele_count(genotype):
    """Number of alternative alleles; haploid genotypes count twice, missing = NaN."""
    if genotype is None or genotype[0] is None:
        return np.nan
    second = genotype[1] if len(genotype) > 1 and genotype[1] is not None else genotype[0]
    return genotype[0] + second


# ---- PCA

vcf = pysam.VariantFile(args.vcf)
samples = list(vcf.header.samples)
genotypes = np.array([[allele_count(record.samples[s]["GT"]) for s in samples]
                      for record in vcf if record.alts is not None and len(record.alts) == 1], float).T
missing = np.where(np.isnan(genotypes))
genotypes[missing] = np.take(np.nanmean(genotypes, axis=0), missing[1])
genotypes = genotypes[:, genotypes.std(0) > 0]
standardised = (genotypes - genotypes.mean(0)) / genotypes.std(0)
u, singular_values, _ = np.linalg.svd(standardised / np.sqrt(standardised.shape[1]), full_matrices=False)
pcs = u * singular_values
variance = singular_values ** 2 / np.sum(singular_values ** 2)

n_pcs = min(6, pcs.shape[1])
with open(os.path.join(args.outdir, "pca.tsv"), "w") as out:
    out.write("sample\tspecies\t" + "\t".join(f"PC{i + 1}" for i in range(n_pcs)) + "\n")
    for i, sample in enumerate(samples):
        out.write(f"{sample}\t{species_of[sample]}\t" + "\t".join(f"{x:.4f}" for x in pcs[i, :n_pcs]) + "\n")
    out.write("variance_explained\t\t" + "\t".join(f"{x:.4f}" for x in variance[:n_pcs]) + "\n")

# ---- plot of PC1 against PC2 and PC3

species = list(dict.fromkeys(species_of[s] for s in samples if s != target))
palette = plt.get_cmap("tab10")
colours = {name: palette(i % 10) for i, name in enumerate(species)}
colours[target] = "black"

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
for ax, (x, y) in zip(axes, [(0, 1), (0, 2)]):
    for i, sample in enumerate(samples):
        name = species_of[sample]
        is_target = sample == target
        in_legend = name in ax.get_legend_handles_labels()[1]
        ax.scatter(pcs[i, x], pcs[i, y], color=colours[name], s=140 if is_target else 90,
                   marker="*" if is_target else "o", edgecolor="k", zorder=3, label=None if in_legend else name)
        ax.annotate(sample, (pcs[i, x], pcs[i, y]), fontsize=6, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel(f"PC{x + 1} ({variance[x] * 100:.1f}%)")
    ax.set_ylabel(f"PC{y + 1} ({variance[y] * 100:.1f}%)")
    ax.axhline(0, lw=.3, c="grey")
    ax.axvline(0, lw=.3, c="grey")
axes[1].legend(fontsize=8, loc="best")
fig.tight_layout()
fig.savefig(os.path.join(args.outdir, "pca.png"), dpi=140)

# ---- distance of the target to the centroid of every species

positions = pcs[:, :DISTANCE_PCS]
target_position = positions[samples.index(target)]
members = {name: positions[[species_of[s] == name for s in samples]] for name in species}
centroids = {name: points.mean(0) for name, points in members.items()}
distances = {name: np.linalg.norm(target_position - centroid) for name, centroid in centroids.items()}
radius = max(np.linalg.norm(point - centroids[parent1_species]) for point in members[parent1_species])
parent1_distance = distances[parent1_species]

path = os.path.join(args.outdir, "pca_distances.txt")
with open(path, "w") as out:
    out.write(f"{pcs.shape[0]} samples x {genotypes.shape[1]} variable sites; variance explained PC1-5: "
              + " ".join(f"{x:.3f}" for x in variance[:5]) + "\n")
    out.write(f"{target} Euclidean distance (PC1-4) to each species centroid:\n")
    for name, distance in sorted(distances.items(), key=lambda item: item[1]):
        out.write(f"  {name:16s} {distance:.3f}\n")
    out.write(f"{parent1_species} cluster radius (max distance to its centroid): {radius:.3f}; "
              f"{target} is {'inside' if parent1_distance <= radius else 'outside'} it ({parent1_distance:.3f})\n")
with open(path) as handle:
    print(handle.read())
