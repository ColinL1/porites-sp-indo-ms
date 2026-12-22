#!/usr/bin/env python3
"""Trees of the Twisst robustness grid for one outgroup: representation of the target x window size x tree method.

Representations of the target:
  rand2     two pseudo-haplotypes, heterozygous sites assigned at random (seed 1)
  phased2   the two WhatsHap haplotypes; only windows inside a phase block >= 30 kb and with at most half of the
            sites heterozygous and unphased
  cons1     one sequence, heterozygous sites as IUPAC codes
Window sizes: 50, 100, 200, 500 SNPs.
Methods: NJ (one tree per tied topology) and ML (FastTree, GTR).

Outputs: <representation>_groups.tsv, and per grid cell <representation>_W<size>_<NJ|ML>_trees.nwk,
_tree_window.txt (window number of each tree) and _windows.tsv
"""
import argparse
import collections
import gzip
import random
import subprocess
import sys
from multiprocessing import Pool

import pysam
from common import nj_all, p_distances, parents, read_references

REPRESENTATIONS = ("rand2", "phased2", "cons1")
WINDOW_SIZES = (50, 100, 200, 500)
MIN_BLOCK = 30_000
MAX_UNPHASED = 0.5
IUPAC = {"AG": "R", "GA": "R", "CT": "Y", "TC": "Y", "AC": "M", "CA": "M", "GT": "K", "TG": "K",
         "AT": "W", "TA": "W", "CG": "S", "GC": "S", "AA": "A", "CC": "C", "GG": "G", "TT": "T"}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--geno", required=True)
parser.add_argument("--phased_vcf", required=True)
parser.add_argument("--block_list", required=True, help="output of whatshap stats --block-list")
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
parser.add_argument("--outgroup", required=True)
parser.add_argument("--outdir", required=True)
parser.add_argument("--threads", type=int, default=32)
args = parser.parse_args()

target, outgroup = args.target_name, args.outgroup
parent1, parent2 = parents(read_references(args.references))
haplotype_a, haplotype_b = f"{target}_a", f"{target}_b"


# ---- input

def read_sites():
    """Sites called in all four genomes: {chrom: [(pos, {name: base}, (target allele 1, 2)), ...]}"""
    sites = collections.defaultdict(list)
    with gzip.open(args.geno, "rt") as handle:
        column = {name: i for i, name in enumerate(next(handle).split())}
        for line in handle:
            fields = line.split()
            bases = {name: fields[column[name]].split("/")[0] for name in (parent1, parent2, outgroup)}
            alleles = tuple(fields[column[target]].split("/"))
            if "N" not in bases.values() and alleles[0] != "N":
                sites[fields[0]].append((int(fields[1]), bases, alleles))
    for chrom_sites in sites.values():
        chrom_sites.sort(key=lambda site: site[0])
    return sites


def read_phased():
    """Phased alleles of the target: {(chrom, pos): (haplotype 1, haplotype 2)}"""
    phased = {}
    for record in pysam.VariantFile(args.phased_vcf):
        call = record.samples[0]
        genotype = call["GT"]
        if genotype is None or None in genotype or not call.phased:
            continue
        alleles = [record.ref.upper()] + [alt.upper() for alt in record.alts]
        phased[(record.chrom, record.pos)] = (alleles[genotype[0]], alleles[genotype[1]])
    return phased


def read_long_blocks():
    """Phase blocks of at least MIN_BLOCK bp: {chrom: [(start, end), ...]}"""
    blocks = collections.defaultdict(list)
    with open(args.block_list) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            _, chrom, _, start, end, _ = line.split()
            if int(end) - int(start) >= MIN_BLOCK:
                blocks[chrom].append((int(start), int(end)))
    return blocks


sites = read_sites()
phased = read_phased()
long_blocks = read_long_blocks()


# ---- alignments

def target_bases(representation, chrom, pos, alleles):
    """Base of the target at one site in every sequence of the representation."""
    if representation == "cons1":
        return (IUPAC["".join(alleles)],)
    is_het = alleles[0] != alleles[1]
    if representation == "rand2":
        return alleles[::-1] if is_het and random.random() < 0.5 else alleles
    return phased.get((chrom, pos), ("N", "N")) if is_het else alleles


def build_windows(representation, size):
    """Alignments {taxon: sequence} and positions (chrom, start, end) of the windows."""
    target_taxa = [target] if representation == "cons1" else [haplotype_a, haplotype_b]
    alignments, positions = [], []
    for chrom, chrom_sites in sites.items():
        for i in range(0, len(chrom_sites) - size + 1, size):
            window = chrom_sites[i:i + size]
            start, end = window[0][0], window[-1][0]
            if representation == "phased2" and not any(block_start <= start and end <= block_end
                                                       for block_start, block_end in long_blocks.get(chrom, [])):
                continue
            columns = [target_bases(representation, chrom, pos, alleles) for pos, _, alleles in window]
            if sum(column[0] == "N" for column in columns) > size * MAX_UNPHASED:
                continue
            alignment = {name: "".join(bases[name] for _, bases, _ in window)
                         for name in (parent1, parent2, outgroup)}
            alignment.update(zip(target_taxa, map("".join, zip(*columns))))
            alignments.append(alignment)
            positions.append((chrom, start, end))
    return [parent1, parent2] + target_taxa + [outgroup], alignments, positions


# ---- trees

def nj_trees(seqs, taxa):
    return nj_all(taxa, p_distances(seqs, taxa))


def ml_tree(seqs, taxa):
    fasta = "".join(f">{taxon}\n{seqs[taxon]}\n" for taxon in taxa)
    run = subprocess.run(["FastTree", "-nt", "-gtr", "-quiet", "-nopr"], input=fasta, capture_output=True, text=True)
    return [run.stdout.strip() or "();"]


def write_cell(prefix, trees, positions):
    with open(f"{prefix}_trees.nwk", "w") as out, open(f"{prefix}_tree_window.txt", "w") as tree_windows:
        for window, window_trees in enumerate(trees):
            for tree in window_trees:
                out.write(tree + "\n")
                tree_windows.write(f"{window}\n")
    with open(f"{prefix}_windows.tsv", "w") as out:
        for chrom, start, end in positions:
            out.write(f"{chrom}\t{start}\t{end}\n")


def write_groups(representation, taxa):
    """Twisst groups: the sequences of the target belong to one group."""
    with open(f"{args.outdir}/{representation}_groups.tsv", "w") as out:
        for taxon in taxa:
            group = target if taxon in (haplotype_a, haplotype_b) else taxon
            out.write(f"{taxon}\t{group}\n")


random.seed(1)
for representation in REPRESENTATIONS:
    for size in WINDOW_SIZES:
        taxa, alignments, positions = build_windows(representation, size)
        if not alignments:
            print(f"{representation} W={size}: no windows", file=sys.stderr)
            continue
        jobs = [(alignment, taxa) for alignment in alignments]
        with Pool(args.threads) as pool:
            for method, function, chunksize in (("NJ", nj_trees, 64), ("ML", ml_tree, 16)):
                trees = pool.starmap(function, jobs, chunksize=chunksize)
                write_cell(f"{args.outdir}/{representation}_W{size}_{method}", trees, positions)
        write_groups(representation, taxa)
        print(f"built {representation} W={size}: {len(alignments)} windows", file=sys.stderr)
