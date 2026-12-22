#!/usr/bin/env python3
"""Twisst summary per outgroup: mean weights (table and bar chart) and weights along the largest scaffolds.

T1 = target with parent1, T2 = target with parent2, T3 = parent1 with parent2.

Outputs: twisst_summary.tsv, twisst_painting.png, twisst_genomewide_bar.png
"""
import argparse
import collections

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from common import by_role, parents, read_references, twisst_weights

MIN_PLOT_LENGTH = 3_000_000
MAX_PLOT_SCAFFOLDS = 30
SCAFFOLD_GAP = 2   # Mb
COLOURS = {"T1": "#1f77b4", "T2": "#d62728", "T3": "#2ca02c"}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--dir", required=True, help="folder with <outgroup>_weights.csv.gz and <outgroup>_windows.tsv")
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
parser.add_argument("--fai", required=True)
args = parser.parse_args()

target = args.target_name
references = read_references(args.references)
parent1, parent2 = parents(references)
outgroups = by_role(references, "outgroup")
with open(args.fai) as handle:
    lengths = {line.split()[0]: int(line.split()[1]) for line in handle}


def read_windows(outgroup):
    """[(chrom, start, T1, T2, T3), ...]; windows without weights are left out."""
    weights = twisst_weights(f"{args.dir}/{outgroup}_weights.csv.gz", parent1, parent2, target)
    with open(f"{args.dir}/{outgroup}_windows.tsv") as handle:
        next(handle)
        windows = [line.split("\t")[:2] for line in handle]
    return [(chrom, int(start), *row) for (chrom, start), row in zip(windows, weights) if np.isfinite(row).all()]


data = {outgroup: read_windows(outgroup) for outgroup in outgroups}
means = {outgroup: np.array([window[2:] for window in data[outgroup]]).mean(0) for outgroup in outgroups}

# ---- table

summary = f"{args.dir}/twisst_summary.tsv"
with open(summary, "w") as out:
    out.write(f"outgroup\tn_windows\tT1_{target}_{parent1}\tT2_{target}_{parent2}\tT3_{parent1}_{parent2}\tplurality\n")
    for outgroup in outgroups:
        t1, t2, t3 = means[outgroup]
        plurality = ("T1", "T2", "T3")[int(means[outgroup].argmax())]
        out.write(f"{outgroup}\t{len(data[outgroup])}\t{t1:.4f}\t{t2:.4f}\t{t3:.4f}\t{plurality}\n")
with open(summary) as handle:
    print(handle.read())

# ---- T1 and T2 along the largest scaffolds

with_windows = {window[0] for windows in data.values() for window in windows}
scaffolds = [chrom for chrom in sorted(lengths, key=lambda chrom: -lengths[chrom])
             if lengths[chrom] >= MIN_PLOT_LENGTH and chrom in with_windows][:MAX_PLOT_SCAFFOLDS]

fig, axes = plt.subplots(len(outgroups), 1, figsize=(14, 3.2 * len(outgroups)), squeeze=False)
for ax, outgroup in zip(axes[:, 0], outgroups):
    by_scaffold = collections.defaultdict(list)
    for chrom, start, t1, t2, _ in data[outgroup]:
        by_scaffold[chrom].append((start, t1, t2))
    offset, ticks = 0, []
    for chrom in scaffolds:
        points = np.array(sorted(by_scaffold.get(chrom, [])), float)
        if len(points):
            x = points[:, 0] / 1e6 + offset
            for column, topology, partner in ((1, "T1", parent1), (2, "T2", parent2)):
                ax.plot(x, points[:, column], ".", ms=1.5, color=COLOURS[topology], alpha=.5,
                        label=f"{topology} ({target},{partner})" if offset == 0 else None)
        ticks.append(offset + lengths[chrom] / 2e6)
        offset += lengths[chrom] / 1e6 + SCAFFOLD_GAP
    ax.axhline(1 / 3, color="grey", lw=.6, ls=":")
    ax.set_ylim(-.02, 1.02)
    ax.set_ylabel(f"outgroup {outgroup}\ntopology weight", fontsize=8)
    ax.set_xticks(ticks)
    ax.set_xticklabels([chrom.replace("_RagTag", "") for chrom in scaffolds], fontsize=5, rotation=90)
    ax.legend(fontsize=7, loc="upper right", markerscale=4)
axes[-1, 0].set_xlabel("concatenated scaffold position (Mb)")
fig.tight_layout()
fig.savefig(f"{args.dir}/twisst_painting.png", dpi=130)

# ---- mean weights

fig, ax = plt.subplots(figsize=(6, 4))
x, width = np.arange(len(outgroups)), .25
bars = [(2, f"T3 ({parent1},{parent2})"), (0, f"T1 ({target},{parent1})"), (1, f"T2 ({target},{parent2})")]
for shift, (column, label) in zip((-width, 0, width), bars):
    ax.bar(x + shift, [means[outgroup][column] for outgroup in outgroups], width, label=label, color=COLOURS[label[:2]])
ax.set_xticks(x)
ax.set_xticklabels(outgroups, fontsize=8)
ax.axhline(1 / 3, color="grey", lw=.6, ls=":")
ax.set_ylabel("mean topology weight")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(f"{args.dir}/twisst_genomewide_bar.png", dpi=130)
