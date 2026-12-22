#!/usr/bin/env python3
"""Position of the target in one gene tree.

Outputs: <locus>.distances.tsv   p-distance of each target sequence to the references: minimum and mean per species
         <locus>.placement.tsv   species in the smallest clade with the target sequence and at least one reference
                                 (tree rooted at the midpoint), and its bootstrap support
"""
import argparse
import collections
import csv

import dendropy

MIN_COLUMNS = 50   # shared columns a distance needs
DISTANCE_COLUMNS = ["locus", "target_seq", "species", "source", "n_refs", "min_pdist", "mean_pdist"]

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--locus", required=True)
parser.add_argument("--tree", required=True, help="Newick tree with support values")
parser.add_argument("--aln", required=True, help="alignment of the tree")
parser.add_argument("--meta", required=True, help="references.tsv")
parser.add_argument("--name", required=True, help="name of the target")
args = parser.parse_args()


def read_fasta(path):
    seqs = {}
    with open(path) as fh:
        for record in fh.read().split(">")[1:]:
            header, *lines = record.strip().split("\n")
            seqs[header.split()[0]] = "".join(lines).upper()
    return seqs


def p_distance(a, b):
    """Differing columns / columns with A, C, G or T in both, and the number of those columns."""
    pairs = [(x, y) for x, y in zip(a, b) if x in "ACGT" and y in "ACGT"]
    n_different = sum(x != y for x, y in pairs)
    return (n_different / len(pairs) if pairs else float("nan")), len(pairs)


def write_table(path, columns, rows):
    with open(path, "w") as out:
        writer = csv.DictWriter(out, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


with open(args.meta) as fh:
    meta = {row["id"]: row for row in csv.DictReader(fh, delimiter="\t")}
seqs = read_fasta(args.aln)
targets = [name for name in seqs if name == args.name or name.startswith(args.name + "_h")]
references = [name for name in seqs if name in meta]

# ---- distances

distance_rows = []
for target in targets:
    distances = collections.defaultdict(list)
    for reference in references:
        distance, n_columns = p_distance(seqs[target], seqs[reference])
        if n_columns >= MIN_COLUMNS:
            distances[meta[reference]["species"], meta[reference]["source"]].append(distance)
    for (species, source), values in distances.items():
        distance_rows.append({"locus": args.locus, "target_seq": target, "species": species, "source": source,
                              "n_refs": len(values), "min_pdist": round(min(values), 4),
                              "mean_pdist": round(sum(values) / len(values), 4)})
distance_rows.sort(key=lambda r: (r["target_seq"], r["min_pdist"]))
write_table(f"{args.locus}.distances.tsv", DISTANCE_COLUMNS, distance_rows)

# ---- placement

tree = dendropy.Tree.get(path=args.tree, schema="newick", preserve_underscores=True)
tree.reroot_at_midpoint(update_bipartitions=False)


def reference_tips(node):
    return [leaf.taxon.label for leaf in node.leaf_iter() if leaf.taxon.label in meta]


placement_rows = []
for target in targets:
    clade = tree.find_node_with_taxon_label(target).parent_node
    while not reference_tips(clade):
        clade = clade.parent_node
    tips = reference_tips(clade)
    nearest = next((row for row in distance_rows if row["target_seq"] == target), None)
    placement_rows.append({"locus": args.locus, "target_seq": target,
                           "sister_species": ",".join(sorted({meta[tip]["species"] for tip in tips})),
                           "clade_refs": len(tips),
                           "ufboot": "root" if clade is tree.seed_node else clade.label or "",
                           "nearest_species": nearest["species"] if nearest else "",
                           "nearest_pdist": nearest["min_pdist"] if nearest else ""})
write_table(f"{args.locus}.placement.tsv", list(placement_rows[0]), placement_rows)
