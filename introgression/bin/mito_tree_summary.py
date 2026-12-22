#!/usr/bin/env python3
"""Mitogenome tree rooted on one sample, and the sister group of the target."""
import argparse

import dendropy

MIN_BRANCH = 1e-5   # shorter branches count as unresolved

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--tree", required=True)
parser.add_argument("--root", required=True)
parser.add_argument("--target_name", required=True)
args = parser.parse_args()

tree = dendropy.Tree.get(path=args.tree, schema="newick", preserve_underscores=True)
tree.reroot_at_edge(tree.find_node_with_taxon_label(args.root).edge, update_bipartitions=True)
print(tree.as_string(schema="newick").strip())
print(tree.as_ascii_plot(plot_metric="length"))

parent = tree.find_node_with_taxon_label(args.target_name).parent_node
sisters = ", ".join(sorted(leaf.taxon.label for leaf in parent.leaf_iter() if leaf.taxon.label != args.target_name))
support = parent.label
is_short = parent.edge.length is not None and parent.edge.length <= MIN_BRANCH
if is_short or support is None:
    print(f"{args.target_name} sister group: unresolved (closest: {sisters}, joined by a zero-length "
          f"branch without bootstrap support)")
else:
    print(f"{args.target_name} sister group: {sisters} (UFBoot {support})")
