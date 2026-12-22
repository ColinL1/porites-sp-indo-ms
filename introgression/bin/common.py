"""Functions shared by the introgression scripts. Positions are in target-assembly coordinates."""
import collections
import csv
import gzip
import itertools
import re
from fractions import Fraction

import numpy as np
import pysam

ROLES = ("parent1", "parent2", "outgroup", "extra")
NAME_PATTERN = re.compile(r"^[A-Za-z0-9_]+$")


def read_references(path):
    """Rows of references.tsv, in file order."""
    with open(path) as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t")
                if row["name"] and not row["name"].startswith("#")]
    for row in rows:
        if row["role"] not in ROLES:
            raise SystemExit(f"{path}: role '{row['role']}' of {row['name']} not in {ROLES}")
        if not NAME_PATTERN.match(row["name"]):
            raise SystemExit(f"{path}: name '{row['name']}' must match {NAME_PATTERN.pattern}")
        row["mito"] = (row.get("mito") or "").strip()
    for role in ("parent1", "parent2"):
        if len(by_role(rows, role)) != 1:
            raise SystemExit(f"{path}: need exactly one {role}")
    if not by_role(rows, "outgroup"):
        raise SystemExit(f"{path}: need at least one outgroup")
    return rows


def by_role(rows, role):
    """Names of the references with this role."""
    return [row["name"] for row in rows if row["role"] == role]


def parents(rows):
    """Names of parent1 and parent2."""
    return by_role(rows, "parent1")[0], by_role(rows, "parent2")[0]


def load_callable(bed):
    """Callable regions as {chrom: sorted, merged [(start, end), ...]}, 0-based half-open."""
    regions = collections.defaultdict(list)
    with open(bed) as handle:
        for line in handle:
            chrom, start, end = line.split()[:3]
            regions[chrom].append((int(start), int(end)))
    for chrom, intervals in regions.items():
        merged = []
        for start, end in sorted(intervals):
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], end))
            else:
                merged.append((start, end))
        regions[chrom] = merged
    return regions


def contains(intervals, pos):
    """True if the 0-based position is inside one of the sorted intervals (binary search)."""
    low, high = 0, len(intervals)
    while low < high:
        middle = (low + high) // 2
        start, end = intervals[middle]
        if pos < start:
            high = middle
        elif pos >= end:
            low = middle + 1
        else:
            return True
    return False


def load_snv(vcf):
    """Biallelic SNVs as {chrom: {1-based position: alternative base}}."""
    snvs = collections.defaultdict(dict)
    for record in pysam.VariantFile(vcf):
        if record.alts is None or len(record.alts) != 1:
            continue
        ref, alt = record.ref.upper(), record.alts[0].upper()
        if len(ref) == len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
            snvs[record.chrom][record.pos] = alt
    return snvs


def topology_class(newick, parent1, parent2, target):
    """Topology '((A,B),C,D);' as 0 = target with parent1, 1 = target with parent2, 2 = parent1 with parent2."""
    newick = newick.replace(" ", "")
    match = re.search(r"\(([^(),;]+),([^(),;]+)\)", newick)
    if not match:
        raise SystemExit(f"cannot parse topology {newick}")
    pair = set(match.groups())
    names = set(re.findall(r"[^(),;]+", newick))
    side = pair if target in pair else names - pair
    partner = (side - {target}).pop()
    return {parent1: 0, parent2: 1}.get(partner, 2)


def twisst_weights(path, parent1, parent2, target):
    """Topology weights as an array (windows x 3), each row scaled to sum 1.

    Columns: T1 = target with parent1, T2 = target with parent2, T3 = parent1 with parent2.
    Windows whose weights sum to 0 are NaN.
    """
    opener = gzip.open if path.endswith(".gz") else open
    topologies, rows = [], []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                topologies.append(line.split(None, 1)[1].strip())
            elif line.strip() and not line.startswith("topo"):
                rows.append([float(x) for x in line.split()])
    columns = [topology_class(topology, parent1, parent2, target) for topology in topologies]
    if sorted(columns) != [0, 1, 2]:
        raise SystemExit(f"{path}: topologies {topologies} do not map one-to-one onto T1/T2/T3")
    raw = np.array(rows, float)
    weights = np.full_like(raw, np.nan)
    total = raw.sum(1)
    valid = total > 0
    for i, column in enumerate(columns):
        weights[valid, column] = raw[valid, i] / total[valid]
    return weights


def p_distances(seqs, taxa):
    """Exact p-distances {frozenset({a, b}): Fraction}; sites with a base other than ACGT are skipped."""
    distances = {}
    for a, b in itertools.combinations(taxa, 2):
        pairs = [(x, y) for x, y in zip(seqs[a], seqs[b]) if x in "ACGT" and y in "ACGT"]
        differences = sum(x != y for x, y in pairs)
        distances[frozenset((a, b))] = Fraction(differences, len(pairs)) if pairs else Fraction(0)
    return distances


def nj_all(taxa, distances):
    """Neighbour joining that follows every tie: one Newick string per distinct unrooted topology.

    A node is a taxon name, or the frozenset of the taxa below it.
    """
    all_taxa = frozenset(taxa)
    found = {}

    def leaves(node):
        return node if isinstance(node, frozenset) else frozenset([node])

    def newick(node, children):
        if node in children:
            return "(" + ",".join(sorted(newick(child, children) for child in children[node])) + ")"
        return node

    def topology_key(splits):
        """Splits written from the side without the first taxon, so that equal topologies have equal keys."""
        sides = {split if taxa[0] not in split else all_taxa - split for split in splits}
        return tuple(sorted(tuple(sorted(side)) for side in sides))

    def join(nodes, dist, children, splits):
        n = len(nodes)
        if n <= 3:
            key = topology_key(splits)
            if key not in found:
                found[key] = "(" + ",".join(sorted(newick(node, children) for node in nodes)) + ");"
            return
        row_sum = {i: sum(dist[frozenset((i, k))] for k in nodes if k != i) for i in nodes}
        q = {(i, j): (n - 2) * dist[frozenset((i, j))] - row_sum[i] - row_sum[j]
             for i, j in itertools.combinations(nodes, 2)}
        q_min = min(q.values())
        tied = [pair for pair, value in q.items() if value == q_min]
        for i, j in sorted(tied, key=lambda pair: (str(pair[0]), str(pair[1]))):
            joined = leaves(i) | leaves(j)
            rest = [k for k in nodes if k not in (i, j)]
            new_dist = dict(dist)
            for k in rest:
                new_dist[frozenset((joined, k))] = (
                    dist[frozenset((i, k))] + dist[frozenset((j, k))] - dist[frozenset((i, j))]) / 2
            is_split = 1 < len(joined) < len(taxa) - 1
            join(rest + [joined], new_dist, {**children, joined: (i, j)}, splits | ({joined} if is_split else set()))

    join(list(taxa), distances, {}, frozenset())
    return [found[key] for key in sorted(found)]
