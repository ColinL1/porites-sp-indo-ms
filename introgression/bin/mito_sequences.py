#!/usr/bin/env python3
"""One mitogenome per sample, oriented like the bait, for the mitogenome tree.

Target, and references with a file in the `mito` column: that sequence, rotated to the start of the bait.
Other references: extracted from the assembly, from the contig with the longest alignment to the bait:
  contig of 0.8 to 1.2 x the bait length    whole contig, rotated, if >= 50% of the bait aligns
  other contigs                             span of the hits on one copy +- 300 bp, if >= 80% of the bait aligns
References below these limits are left out.

Outputs: mito_seqs.fasta, mito_sources.tsv
"""
import argparse
import os
import subprocess
import sys
from collections import namedtuple
from multiprocessing import Pool

from common import read_references

MARGIN = 300
MIN_COVERAGE_WHOLE = 0.5
MIN_COVERAGE_SEGMENT = 0.8
MAX_OFFSET_DIFFERENCE = 2000   # bp of indels between hits on the same copy
COMPLEMENT = str.maketrans("ACGTRYKMSWNacgtrykmswn", "TGCAYRMKSWNtgcayrmkswn")

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
parser.add_argument("--target_mito", required=True)
parser.add_argument("--target_source", default="given")
parser.add_argument("--bait", required=True)
parser.add_argument("--outdir", required=True)
parser.add_argument("--threads", type=int, default=8)
args = parser.parse_args()


class Hit(namedtuple("Hit", "bait_length bait_start bait_end strand contig contig_length start end block_length")):
    """Alignment of the bait to a contig."""

    @property
    def offset(self):
        """Contig position of bait position 0; equal for hits on the same copy."""
        return self.start - self.bait_start if self.strand == "+" else self.end + self.bait_start


def bait_hits(fasta):
    """Hits of the bait on a FASTA file, longest alignment first."""
    run = subprocess.run(["minimap2", "-x", "asm20", "-t", "1", fasta, args.bait],
                         capture_output=True, text=True, check=True)
    hits = []
    for line in run.stdout.splitlines():
        f = line.split("\t")   # PAF
        hits.append(Hit(int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8]), int(f[10])))
    return sorted(hits, key=lambda hit: -hit.block_length)


def read_fasta(path, only=None):
    """{name: sequence}, or only the sequence named `only`."""
    parts, name = {}, None
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if only is not None and name == only:
                    break
                name = line[1:].split()[0]
                if only is None or name == only:
                    parts[name] = []
            elif name in parts:
                parts[name].append(line.strip())
    return {name: "".join(lines) for name, lines in parts.items()}


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def rotate_to_bait(seq, contig_hits):
    """Circular sequence on the strand of the bait, starting where the bait starts."""
    first = min(contig_hits, key=lambda hit: hit.bait_start)
    length = len(seq)
    if first.strand == "+":
        start = (first.start - first.bait_start) % length
    else:
        seq = reverse_complement(seq)
        start = length - 1 - (first.end - 1 + first.bait_start) % length
    return seq[start:] + seq[:start]


def given_mitogenome(name, path, source):
    """(name, sequence, source) of a mitogenome file; of several contigs, the one with the longest hit."""
    seqs = read_fasta(path)
    clean = f"{args.outdir}/.{name}.fa"
    with open(clean, "w") as out:
        out.write("".join(f">{contig}\n{seq}\n" for contig, seq in seqs.items()))
    hits = bait_hits(clean)
    os.remove(clean)
    if not hits:
        return name, None, f"{source}: no bait hit"
    contig = hits[0].contig
    seq = rotate_to_bait(seqs[contig], [hit for hit in hits if hit.contig == contig])
    return name, seq, f"{source} {os.path.basename(path)}:{contig}"


def extracted_mitogenome(name, assembly):
    """(name, sequence, source) of the mitogenome in an assembly; sequence None if there is none."""
    hits = bait_hits(assembly)
    if not hits:
        return name, None, "no bait hit"
    best = hits[0]
    contig, length = best.contig, best.contig_length
    contig_hits = [hit for hit in hits if hit.contig == contig]
    copy = [hit for hit in contig_hits
            if hit.strand == best.strand and abs(hit.offset - best.offset) <= MAX_OFFSET_DIFFERENCE]
    covered = set()
    for hit in copy:
        covered.update(range(hit.bait_start, hit.bait_end))
    coverage = len(covered) / best.bait_length

    is_whole = 0.8 * best.bait_length <= length <= 1.2 * best.bait_length
    if coverage < (MIN_COVERAGE_WHOLE if is_whole else MIN_COVERAGE_SEGMENT):
        return name, None, (f"skipped: hits on {contig} ({length} bp) cover {coverage:.0%} of the bait "
                            "(partial copy or NUMT)")
    seq = read_fasta(assembly, contig)[contig]
    if is_whole:
        return name, rotate_to_bait(seq, contig_hits), f"extracted {contig} (whole contig, {coverage:.0%} of bait)"
    start = max(0, min(hit.start for hit in copy) - MARGIN)
    end = min(length, max(hit.end for hit in copy) + MARGIN)
    seq = seq[start:end]
    if best.strand == "-":
        seq = reverse_complement(seq)
    return name, seq, f"extracted {contig}:{start + 1}-{end} ({coverage:.0%} of bait)"


jobs = [(given_mitogenome, (args.target_name, args.target_mito, args.target_source))]
for row in read_references(args.references):
    if row["mito"]:
        jobs.append((given_mitogenome, (row["name"], row["mito"], "given")))
    else:
        jobs.append((extracted_mitogenome, (row["name"], row["fasta"])))
with Pool(min(args.threads, len(jobs))) as pool:
    results = [pool.apply_async(function, arguments) for function, arguments in jobs]
    results = [result.get() for result in results]

sources = f"{args.outdir}/mito_sources.tsv"
with open(f"{args.outdir}/mito_seqs.fasta", "w") as fasta, open(sources, "w") as table:
    table.write("sample\tsource\tlength\n")
    for name, seq, source in results:
        table.write(f"{name}\t{source}\t{len(seq or '')}\n")
        if seq:
            fasta.write(f">{name}\n{seq}\n")
        else:
            print(f"WARN {name}: {source}", file=sys.stderr)
with open(sources) as handle:
    print(handle.read())
