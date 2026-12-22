#!/usr/bin/env python3
"""Topology weights per window: mean over the trees of the window, after scaling each tree's weights to sum 1.

usage: twisst_average.py <per-tree weights.csv.gz> <tree_window.txt> <out weights.csv.gz>
"""
import gzip
import sys

import numpy as np

weights_file, tree_window_file, out_file = sys.argv[1:4]

header, rows = [], []
with gzip.open(weights_file, "rt") as handle:
    for line in handle:
        if line.startswith(("#", "topo")):
            header.append(line)
        elif line.strip():
            rows.append([float(x) for x in line.split()])
weights = np.array(rows, float)
window_of_tree = np.loadtxt(tree_window_file, dtype=int, ndmin=1)
if len(weights) != len(window_of_tree):
    raise SystemExit(f"{weights_file}: {len(weights)} weight rows but {len(window_of_tree)} trees")

total = weights.sum(1, keepdims=True)
weights = np.divide(weights, total, out=np.zeros_like(weights), where=total > 0)

n_windows = window_of_tree.max() + 1
sums = np.zeros((n_windows, weights.shape[1]))
n_trees = np.zeros(n_windows)
np.add.at(sums, window_of_tree, weights)
np.add.at(n_trees, window_of_tree, (total[:, 0] > 0).astype(float))

with gzip.open(out_file, "wt") as out:
    out.writelines(header)
    for window_sum, n in zip(sums, n_trees):
        out.write("\t".join(f"{x / n:.6g}" if n else "0" for x in window_sum) + "\n")
