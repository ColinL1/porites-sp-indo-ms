#!/usr/bin/env python3
"""Correlation of the topology weights with features of the assembly, for the rand2 W=200 NJ windows.

Features per window:
  depth, depth_z       mean ONT depth, and |depth - median| / median
  n_joins, join_dist   RagTag joins in the window, and bp to the nearest join (with --agp)
  p1_call, p2_call     length of the callable segment of each parent at the window midpoint
Clean windows: depth within 25% of the median, no join, and both callable segments >= 20 kb.

Outputs: context.tsv, context_summary.txt
"""
import argparse
import collections
import csv
import gzip

import numpy as np
from common import parents, read_references, twisst_weights

MAX_DEPTH_DEVIATION = 0.25
MIN_SEGMENT = 20_000
NO_JOIN = 1e9              # join_dist on scaffolds without joins

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--dir", required=True, help="folder with the robustness grid")
parser.add_argument("--depth", required=True, help="mosdepth <prefix>.regions.bed.gz")
parser.add_argument("--aln_dir", required=True)
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
parser.add_argument("--agp", default="")
args = parser.parse_args()

parent1, parent2 = parents(read_references(args.references))


def read_depth(path):
    """{chrom: [(start, end, depth), ...]}"""
    depth = collections.defaultdict(list)
    with gzip.open(path, "rt") as handle:
        for line in handle:
            chrom, start, end, value = line.split()
            depth[chrom].append((int(start), int(end), float(value)))
    return depth


def read_joins(path):
    """Midpoints of the scaffolding gaps (AGP type U): {chrom: [position, ...]}"""
    joins = collections.defaultdict(list)
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not line.startswith("#") and len(fields) > 4 and fields[4] == "U":
                joins[fields[0]].append((int(fields[1]) + int(fields[2])) // 2)
    return joins


def read_segments(path):
    segments = collections.defaultdict(list)
    with open(path) as handle:
        for line in handle:
            chrom, start, end = line.split()[:3]
            segments[chrom].append((int(start), int(end)))
    return segments


def segment_length(segments, chrom, pos):
    return next((end - start for start, end in segments.get(chrom, []) if start <= pos < end), 0)


def correlation(x, y):
    valid = np.isfinite(x) & np.isfinite(y)
    return np.corrcoef(x[valid], y[valid])[0, 1] if valid.sum() >= 20 else np.nan


# ---- input

grid_cell = f"{args.dir}/rand2_W200_NJ"
weights = twisst_weights(f"{grid_cell}_weights.csv.gz", parent1, parent2, args.target_name)
with open(f"{grid_cell}_windows.tsv") as handle:
    windows = [(chrom, int(start), int(end)) for chrom, start, end in map(str.split, handle)]

depth = read_depth(args.depth)
all_depths = np.array([value for bins in depth.values() for _, _, value in bins])
median_depth = np.median(all_depths[all_depths > 0])
joins = read_joins(args.agp) if args.agp else {}
segments1 = read_segments(f"{args.aln_dir}/{parent1}.callable.bed")
segments2 = read_segments(f"{args.aln_dir}/{parent2}.callable.bed")

# ---- features per window

rows = []
for (chrom, start, end), (t1, t2, t3) in zip(windows, weights):
    if not np.isfinite([t1, t2, t3]).all():
        continue
    window_depths = [value for bin_start, bin_end, value in depth.get(chrom, [])
                     if bin_end > start and bin_start < end]
    mean_depth = np.mean(window_depths) if window_depths else np.nan
    midpoint = (start + end) // 2
    row = dict(chrom=chrom, start=start, end=end, T1=t1, T2=t2, T3=t3, depth=mean_depth,
               depth_z=abs(mean_depth - median_depth) / median_depth)
    if args.agp:
        chrom_joins = joins.get(chrom, [])
        row["n_joins"] = sum(start <= join <= end for join in chrom_joins)
        row["join_dist"] = min((abs(join - midpoint) for join in chrom_joins), default=NO_JOIN)
    row["p1_call"] = segment_length(segments1, chrom, midpoint)
    row["p2_call"] = segment_length(segments2, chrom, midpoint)
    rows.append(row)

with open(f"{args.dir}/context.tsv", "w") as out:
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

# ---- correlations, and clean against other windows

data = {column: np.array([row[column] for row in rows], float) for column in rows[0] if column != "chrom"}
has_depth = np.isfinite(data["depth"])
clean = (has_depth & (data["depth_z"] < MAX_DEPTH_DEVIATION)
         & (data["p1_call"] >= MIN_SEGMENT) & (data["p2_call"] >= MIN_SEGMENT))
if args.agp:
    clean &= data["n_joins"] == 0
messy = has_depth & ~clean
features = [column for column in data if column not in ("start", "end", "T1", "T2", "T3")]


def mean_weights(selection):
    return [data[topology][selection].mean() for topology in ("T1", "T2", "T3")]


summary = f"{args.dir}/context_summary.txt"
with open(summary, "w") as out:
    t1, t2, t3 = mean_weights(has_depth)
    out.write(f"parent1 = {parent1}; parent2 = {parent2}; AGP: {args.agp or 'none (join columns skipped)'}\n")
    out.write(f"windows = {has_depth.sum()}; genome-wide median ONT depth = {median_depth:.1f}x\n")
    out.write(f"mean weights: T1={t1:.3f} T2={t2:.3f} T3={t3:.3f}\n\n")
    out.write("Pearson r (context vs topology weight)\ncontext\tr_T1\tr_T2\tr_T3\n")
    for feature in features:
        r = [correlation(data[feature], data[topology]) for topology in ("T1", "T2", "T3")]
        out.write(feature + "".join(f"\t{value:+.3f}" for value in r) + "\n")
    for label, selection in (("clean", clean), ("messy", messy)):
        t1, t2, t3 = mean_weights(selection)
        out.write(f"\n{label} windows: {selection.sum()}  T1={t1:.3f}  T2={t2:.3f}  T3={t3:.3f}  "
                  f"T1-T2={t1 - t2:+.3f}")
    out.write("\n")
with open(summary) as handle:
    print(handle.read())
