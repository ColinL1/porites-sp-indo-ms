#!/usr/bin/env python3
"""Mean topology weights of every cell of the Twisst robustness grid: robustness_summary.tsv."""
import argparse
import glob
import os
import re

import numpy as np
from common import parents, read_references, twisst_weights

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--dir", required=True, help="folder with the robustness grid")
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
args = parser.parse_args()

parent1, parent2 = parents(read_references(args.references))
rows = []
for path in glob.glob(f"{args.dir}/*_W*_*_weights.csv.gz"):
    cell = re.match(r"(\w+?)_W(\d+)_(NJ|ML)_weights", os.path.basename(path))
    representation, window, method = cell.groups()
    weights = twisst_weights(path, parent1, parent2, args.target_name)
    weights = weights[np.isfinite(weights).all(1)]
    rows.append((representation, int(window), method, len(weights), *weights.mean(0)))

summary = f"{args.dir}/robustness_summary.tsv"
with open(summary, "w") as out:
    out.write("representation\twindow_snps\tmethod\tn_windows\tT1\tT2\tT3\tplurality\n")
    for representation, window, method, n_windows, *means in sorted(rows):
        plurality = ("T1", "T2", "T3")[int(np.argmax(means))]
        out.write(f"{representation}\t{window}\t{method}\t{n_windows}\t"
                  + "\t".join(f"{mean:.4f}" for mean in means) + f"\t{plurality}\n")
with open(summary) as handle:
    print(handle.read())
