#!/usr/bin/env python3
"""Where the target falls in one gene tree.

 - distances: p-distance of each target sequence to every reference sequence (columns where both are
   A/C/G/T); per species: minimum and mean -> <locus>.distances.tsv
 - placement: per target sequence, the species of the reference tips in the smallest clade that holds
   it and at least one reference (midpoint-rooted tree), with that clade's bootstrap support
   -> one row per target sequence in <locus>.placement.tsv
"""
import argparse, collections, csv
import dendropy

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--locus", required=True)
ap.add_argument("--tree", required=True)
ap.add_argument("--aln", required=True)
ap.add_argument("--meta", required=True, help="references.tsv")
ap.add_argument("--name", required=True)
a = ap.parse_args()

with open(a.meta) as fh:
    meta = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t")}
seqs = {}
with open(a.aln) as fh:
    for block in fh.read().split(">")[1:]:
        h, *b = block.strip().split("\n")
        seqs[h.split()[0]] = "".join(b).upper()
targets = [s for s in seqs if s == a.name or s.startswith(a.name + "_h")]
refs = [s for s in seqs if s in meta]


def pdist(x, y):
    n = d = 0
    for p, q in zip(x, y):
        if p in "ACGT" and q in "ACGT":
            n += 1; d += p != q
    return d / n if n else float("nan"), n


rows = []
for t in targets:
    per = collections.defaultdict(list)
    for r in refs:
        d, n = pdist(seqs[t], seqs[r])
        if n >= 50:
            per[(meta[r]["species"], meta[r]["source"])].append(d)
    for (sp, src), ds in per.items():
        rows.append(dict(locus=a.locus, target_seq=t, species=sp, source=src, n_refs=len(ds),
                         min_pdist=round(min(ds), 4), mean_pdist=round(sum(ds) / len(ds), 4)))
rows.sort(key=lambda r: (r["target_seq"], r["min_pdist"]))
with open(f"{a.locus}.distances.tsv", "w") as fh:
    w = csv.DictWriter(fh, ["locus", "target_seq", "species", "source", "n_refs", "min_pdist", "mean_pdist"],
                       delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)

tree = dendropy.Tree.get(path=a.tree, schema="newick", preserve_underscores=True)
tree.reroot_at_midpoint(update_bipartitions=False)
out = []
for t in targets:
    leaf = tree.find_node_with_taxon_label(t)
    node = leaf.parent_node
    while node is not None:
        sp = sorted({meta[l.taxon.label]["species"] for l in node.leaf_iter() if l.taxon.label in meta})
        if sp:
            break
        node = node.parent_node
    best = [r for r in rows if r["target_seq"] == t][:1]
    out.append(dict(locus=a.locus, target_seq=t, sister_species=",".join(sp),
                    clade_refs=sum(l.taxon.label in meta for l in node.leaf_iter()),
                    ufboot=(node.label or "") if node is not tree.seed_node else "root",
                    nearest_species=best[0]["species"] if best else "",
                    nearest_pdist=best[0]["min_pdist"] if best else ""))
with open(f"{a.locus}.placement.tsv", "w") as fh:
    w = csv.DictWriter(fh, list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(out)
