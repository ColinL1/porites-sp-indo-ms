#!/usr/bin/env python3
"""Ancestry of the two haplotypes of the target at the diagnostic sites, from the haplotagged ONT reads.

Each haplotype allele is P1 (parent1), P2 (parent2), o (other) or ? (no call). Site patterns:
  HOM_P1, HOM_P2   both haplotypes carry the allele of the same parent
  HET_opposite     one haplotype each (pattern of an F1 hybrid)
  half_<class>     only one haplotype called
  other            any other combination

Outputs: site_ancestry.tsv.gz, block_ancestry.tsv (phase blocks), window_ancestry.tsv (100 kb),
ancestry_summary.txt, ancestry_painting.png
"""
import argparse
import collections
import gzip
import sys
from multiprocessing import Pool

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pysam
from common import parents, read_references

WINDOW = 100_000
MIN_READS = 3             # reads per haplotype for a call
MIN_FRACTION = 0.75       # share of the reads that agree
MIN_BASE_QUALITY = 7
MIN_BLOCK_SITES = 10
CHUNK = 1_000_000         # bp per pileup job
MIN_PLOT_LENGTH = 3_000_000
MAX_PLOT_SCAFFOLDS = 30

Site = collections.namedtuple("Site", "chrom pos ref p1 p2 h1 h2 h1_class h2_class ps pattern")

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--diag", required=True, help="diagnostic_sites.tsv.gz")
parser.add_argument("--bam", required=True, help="haplotagged BAM")
parser.add_argument("--fai", required=True)
parser.add_argument("--references", required=True)
parser.add_argument("--outdir", required=True)
parser.add_argument("--threads", type=int, default=32)
args = parser.parse_args()

parent1, parent2 = parents(read_references(args.references))

diagnostic = collections.defaultdict(dict)   # chrom -> pos -> (ref, parent1 allele, parent2 allele)
with gzip.open(args.diag, "rt") as handle:
    next(handle)
    for line in handle:
        chrom, pos, ref, allele1, allele2 = line.rstrip("\n").split("\t")
        diagnostic[chrom][int(pos)] = (ref, allele1, allele2)


def haplotype_base(counts):
    """Consensus base of one haplotype, or None."""
    total = sum(counts.values())
    if total < MIN_READS:
        return None
    base, n = max(counts.items(), key=lambda item: item[1])
    return base if n / total >= MIN_FRACTION else None


def allele_class(base, allele1, allele2):
    if base is None:
        return "?"
    if base == allele1:
        return "P1"
    if base == allele2:
        return "P2"
    return "o"


def site_pattern(class1, class2):
    if {class1, class2} <= {"P1", "P2"}:
        return "HET_opposite" if class1 != class2 else f"HOM_{class1}"
    if "?" in (class1, class2):
        return "half_" + (class1 if class2 == "?" else class2)
    return "other"


def count_bases(chrom, start, end, positions):
    """Read counts at the positions: {haplotype: {pos: Counter(base)}} and {pos: Counter(phase set)}."""
    bases = {1: collections.defaultdict(collections.Counter), 2: collections.defaultdict(collections.Counter)}
    phase_sets = collections.defaultdict(collections.Counter)
    bam = pysam.AlignmentFile(args.bam)
    for column in bam.pileup(chrom, start, end, min_base_quality=MIN_BASE_QUALITY, truncate=True,
                             stepper="samtools", ignore_orphans=False, max_depth=200):
        pos = column.reference_pos + 1
        if pos not in positions:
            continue
        for read in column.pileups:
            if read.is_del or read.is_refskip or read.query_position is None:
                continue
            alignment = read.alignment
            if not alignment.has_tag("HP"):
                continue
            base = alignment.query_sequence[read.query_position].upper()
            if base not in "ACGT":
                continue
            haplotype = alignment.get_tag("HP")
            if haplotype in bases:
                bases[haplotype][pos][base] += 1
            if alignment.has_tag("PS"):
                phase_sets[pos][alignment.get_tag("PS")] += 1
    return bases, phase_sets


def process_chunk(job):
    """Sites of one chunk with at least one haplotype called."""
    chrom, start, end = job
    positions = {pos: alleles for pos, alleles in diagnostic[chrom].items() if start < pos <= end}
    bases, phase_sets = count_bases(chrom, start, end, positions)
    sites = []
    for pos, (ref, allele1, allele2) in positions.items():
        h1 = haplotype_base(bases[1].get(pos, {}))
        h2 = haplotype_base(bases[2].get(pos, {}))
        if h1 is None and h2 is None:
            continue
        class1, class2 = allele_class(h1, allele1, allele2), allele_class(h2, allele1, allele2)
        phase_set = phase_sets[pos].most_common(1)[0][0] if phase_sets.get(pos) else -1
        sites.append(Site(chrom, pos, ref, allele1, allele2, h1 or ".", h2 or ".", class1, class2, phase_set,
                          site_pattern(class1, class2)))
    return sites


def fraction(n1, n2):
    return n1 / (n1 + n2) if n1 + n2 else float("nan")


def parent_side(p1_fraction):
    """Parent that a haplotype of a phase block comes from."""
    if p1_fraction != p1_fraction:
        return "?"
    if p1_fraction >= 0.8:
        return "P1"
    return "P2" if p1_fraction <= 0.2 else "mixed"


def block_call(side1, side2):
    if {side1, side2} == {"P1", "P2"}:
        return "opposite"
    if side1 == side2 and side1 in ("P1", "P2"):
        return f"both_{side1}"
    return f"{side1}/{side2}"


def aggregate(sites, key):
    """Counters of allele classes ('h1P1', ...), patterns and sites ('n') per group."""
    groups = collections.defaultdict(collections.Counter)
    for site in sites:
        group = groups[key(site)]
        group["n"] += 1
        group["h1" + site.h1_class] += 1
        group["h2" + site.h2_class] += 1
        group[site.pattern] += 1
    return groups


COUNT_COLUMNS = ["h1P1", "h1P2", "h2P1", "h2P2", "HET_opposite", "HOM_P1", "HOM_P2"]
COUNT_HEADER = "h1_P1\th1_P2\th2_P1\th2_P2\thet_opposite\thom_P1\thom_P2\th1_P1frac\th2_P1frac"


def count_fields(group):
    """Fields under COUNT_HEADER."""
    counts = [str(group[column]) for column in COUNT_COLUMNS]
    fractions = [fraction(group["h1P1"], group["h1P2"]), fraction(group["h2P1"], group["h2P2"])]
    return "\t".join(counts + [f"{value:.3f}" for value in fractions])


def write_sites(sites):
    with gzip.open(f"{args.outdir}/site_ancestry.tsv.gz", "wt") as out:
        out.write("\t".join(Site._fields) + "\n")
        for site in sites:
            out.write("\t".join(map(str, site)) + "\n")


def write_blocks(sites):
    """Phase blocks with enough sites; returns the number of blocks per call."""
    phased = [site for site in sites if site.ps != -1]
    blocks = aggregate(phased, key=lambda site: (site.chrom, site.ps))
    positions = collections.defaultdict(list)
    for site in phased:
        positions[(site.chrom, site.ps)].append(site.pos)
    calls = collections.Counter()
    with open(f"{args.outdir}/block_ancestry.tsv", "w") as out:
        out.write(f"chrom\tps\tstart\tend\tn\t{COUNT_HEADER}\tcall\n")
        for (chrom, phase_set), block in sorted(blocks.items()):
            if block["n"] < MIN_BLOCK_SITES:
                continue
            block_positions = positions[(chrom, phase_set)]
            call = block_call(parent_side(fraction(block["h1P1"], block["h1P2"])),
                              parent_side(fraction(block["h2P1"], block["h2P2"])))
            calls[call] += 1
            out.write(f"{chrom}\t{phase_set}\t{min(block_positions)}\t{max(block_positions)}\t{block['n']}\t"
                      f"{count_fields(block)}\t{call}\n")
    return calls


def write_windows(sites):
    windows = aggregate(sites, key=lambda site: (site.chrom, site.pos // WINDOW))
    with open(f"{args.outdir}/window_ancestry.tsv", "w") as out:
        out.write(f"chrom\twin_start\tn\t{COUNT_HEADER}\n")
        for (chrom, index), window in sorted(windows.items()):
            out.write(f"{chrom}\t{index * WINDOW}\t{window['n']}\t{count_fields(window)}\n")
    return windows


def write_summary(sites, block_calls):
    n_diagnostic = sum(len(positions) for positions in diagnostic.values())
    patterns = collections.Counter(site.pattern for site in sites)
    h1 = collections.Counter(site.h1_class for site in sites)
    h2 = collections.Counter(site.h2_class for site in sites)
    n1, n2 = h1["P1"] + h2["P1"], h1["P2"] + h2["P2"]
    path = f"{args.outdir}/ancestry_summary.txt"
    with open(path, "w") as out:
        out.write(f"parent1 (P1) = {parent1}; parent2 (P2) = {parent2}\n")
        out.write(f"diagnostic sites: {n_diagnostic}\n")
        out.write(f"sites with >= 1 haplotype-resolved call: {len(sites)}\n\nsite patterns:\n")
        for pattern, n in patterns.most_common():
            out.write(f"  {pattern:14s} {n:9d}  ({100 * n / len(sites):.1f}%)\n")
        out.write(f"\nallele matches genome-wide: P1={n1}  P2={n2}  P1_fraction={fraction(n1, n2):.4f}\n")
        for name, counts in (("H1", h1), ("H2", h2)):
            out.write(f"  {name}: P1={counts['P1']} P2={counts['P2']}  "
                      f"P1_fraction={fraction(counts['P1'], counts['P2']):.4f}\n")
        out.write(f"\nphase blocks with >= {MIN_BLOCK_SITES} resolved sites: {sum(block_calls.values())}\n")
        for call, n in block_calls.most_common():
            out.write(f"  block call {call:12s}: {n}\n")
    with open(path) as handle:
        print(handle.read())


def plot_windows(windows):
    """Stacked share of the three main patterns per window, one row per large scaffold."""
    with open(args.fai) as handle:
        lengths = [(line.split()[0], int(line.split()[1])) for line in handle]
    rows = collections.defaultdict(list)
    for (chrom, index), window in windows.items():
        rows[chrom].append((index * WINDOW, window["n"], window["HOM_P1"], window["HOM_P2"], window["HET_opposite"]))
    scaffolds = [chrom for chrom, length in sorted(lengths, key=lambda item: -item[1])
                 if length >= MIN_PLOT_LENGTH and chrom in rows][:MAX_PLOT_SCAFFOLDS]

    fig, axes = plt.subplots(len(scaffolds), 1, figsize=(15, 1.15 * len(scaffolds)), squeeze=False)
    for ax, chrom in zip(axes[:, 0], scaffolds):
        data = np.array(sorted(rows[chrom]), float)
        x, n = data[:, 0] / 1e6, data[:, 1].clip(1)
        hom1, hom2, het = data[:, 2] / n, data[:, 3] / n, data[:, 4] / n
        ax.fill_between(x, 0, hom1, color="#1f77b4", alpha=.7, step="mid", label=f"HOM {parent1}")
        ax.fill_between(x, hom1, hom1 + hom2, color="#d62728", alpha=.7, step="mid", label=f"HOM {parent2}")
        ax.fill_between(x, hom1 + hom2, hom1 + hom2 + het, color="#7f7f7f", alpha=.7, step="mid",
                        label="HET opposite")
        ax.set_ylim(0, 1)
        ax.set_yticks([0, 1])
        ax.set_ylabel(chrom.replace("_RagTag", ""), fontsize=6, rotation=0, ha="right", va="center")
        ax.tick_params(labelsize=6)
    axes[0, 0].legend(fontsize=7, ncol=3, loc="upper right")
    axes[-1, 0].set_xlabel("position (Mb)")
    fig.tight_layout()
    fig.savefig(f"{args.outdir}/ancestry_painting.png", dpi=130)


if __name__ == "__main__":
    jobs = [(chrom, start, start + CHUNK) for chrom in diagnostic
            for start in range(0, max(diagnostic[chrom]) + 1, CHUNK)]
    with Pool(args.threads) as pool:
        all_sites = sorted(site for chunk in pool.map(process_chunk, jobs, chunksize=1) for site in chunk)
    print(f"{len(all_sites)} diagnostic sites with a haplotype-resolved call", file=sys.stderr)

    write_sites(all_sites)
    write_summary(all_sites, write_blocks(all_sites))
    plot_windows(write_windows(all_sites))
