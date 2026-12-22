#!/usr/bin/env python3
"""Position of one marker locus in the target, from the BLAST hits of its reference sequences.

region:  hits on one sequence, at most --gap bp apart
copy:    region to which at least --copy_frac of the references align over at least --copy_cov of their length
locus:   the region with the highest summed bit score
Primers are searched, with gaps allowed, in the locus +/- --flank bp.

Outputs: <locus>.regions.tsv   all regions
         <locus>.locus.tsv     the locus: position, copies, gene models, primers
         <locus>.bed
"""
import argparse
import collections
import csv
import sys

import pysam

REGION_COLUMNS = ["seq", "start", "end", "strand", "n_refs", "n_refs_full", "mean_pid", "bits", "copy"]
COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--locus", required=True)
parser.add_argument("--blast", required=True, help="blastn -outfmt '6 qseqid sseqid pident length mismatch gapopen "
                                                   "qstart qend sstart send evalue bitscore qlen'")
parser.add_argument("--fasta", required=True, help="target FASTA (indexed)")
parser.add_argument("--gff", help="gene models of the target")
parser.add_argument("--primers", required=True)
parser.add_argument("--gap", type=int, default=2000)
parser.add_argument("--copy_cov", type=float, default=0.8)
parser.add_argument("--copy_frac", type=float, default=0.5)
parser.add_argument("--flank", type=int, default=500)
args = parser.parse_args()
locus = args.locus


# ---- BLAST hits and regions

def read_hits(path):
    """{target sequence: hits}"""
    hits = collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            (query, seq, identity, _length, _mismatches, _gaps, q_start, q_end, s_start, s_end, _evalue, bits,
             q_length) = line.split()
            s_start, s_end = int(s_start), int(s_end)
            hits[seq].append({"query": query, "query_length": int(q_length),
                              "query_start": int(q_start), "query_end": int(q_end),
                              "start": min(s_start, s_end), "end": max(s_start, s_end),
                              "strand": "+" if s_start <= s_end else "-",
                              "identity": float(identity), "bits": float(bits)})
    return hits


def split_regions(hits):
    """Hits of one sequence as lists of neighbouring hits."""
    hits = sorted(hits, key=lambda h: h["start"])
    regions = [[hits[0]]]
    region_end = hits[0]["end"]
    for hit in hits[1:]:
        if hit["start"] - region_end <= args.gap:
            regions[-1].append(hit)
            region_end = max(region_end, hit["end"])
        else:
            regions.append([hit])
            region_end = hit["end"]
    return regions


def covered_fraction(query_hits):
    covered = set()
    for hit in query_hits:
        covered.update(range(hit["query_start"], hit["query_end"] + 1))
    return len(covered) / query_hits[0]["query_length"]


def summarize(seq, hits, n_queries):
    by_query = collections.defaultdict(list)
    for hit in hits:
        by_query[hit["query"]].append(hit)
    best_hits = [max(query_hits, key=lambda h: h["bits"]) for query_hits in by_query.values()]
    n_full = sum(covered_fraction(query_hits) >= args.copy_cov for query_hits in by_query.values())
    return {"seq": seq,
            "start": min(h["start"] for h in hits),
            "end": max(h["end"] for h in hits),
            "strand": collections.Counter(h["strand"] for h in hits).most_common(1)[0][0],
            "n_refs": len(by_query),
            "n_refs_full": n_full,
            "mean_pid": round(sum(h["identity"] for h in best_hits) / len(best_hits), 2),
            "bits": round(sum(h["bits"] for h in best_hits), 1),
            "copy": "yes" if n_full >= args.copy_frac * n_queries else "no"}


hits_by_seq = read_hits(args.blast)
if not hits_by_seq:
    raise SystemExit(f"{locus}: no BLAST hits")
n_queries = len({hit["query"] for hits in hits_by_seq.values() for hit in hits})

regions = [summarize(seq, region, n_queries) for seq, hits in hits_by_seq.items() for region in split_regions(hits)]
regions.sort(key=lambda r: -r["bits"])
best = regions[0]
n_copies = sum(r["copy"] == "yes" for r in regions)
other_copies = [r for r in regions[1:] if r["copy"] == "yes"]

with open(f"{locus}.regions.tsv", "w") as out:
    writer = csv.DictWriter(out, REGION_COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(regions)


# ---- primers

def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def fit(primer, text):
    """Alignment of the whole primer to a part of the text with the fewest edits: edits, start, end, both rows."""
    n, m = len(primer), len(text)
    cost = [[0] * (m + 1)]
    for i in range(1, n + 1):
        row = [i] + [0] * m
        for j in range(1, m + 1):
            row[j] = min(cost[i - 1][j - 1] + (primer[i - 1] != text[j - 1]), cost[i - 1][j] + 1, row[j - 1] + 1)
        cost.append(row)

    end = min(range(m + 1), key=lambda k: cost[n][k])
    primer_row, text_row = [], []
    i, j = n, end
    while i > 0:
        if j > 0 and cost[i][j] == cost[i - 1][j - 1] + (primer[i - 1] != text[j - 1]):
            i -= 1
            j -= 1
            primer_row.append(primer[i])
            text_row.append(text[j])
        elif cost[i][j] == cost[i - 1][j] + 1:
            i -= 1
            primer_row.append(primer[i])
            text_row.append("-")
        else:
            j -= 1
            primer_row.append("-")
            text_row.append(text[j])
    return cost[n][end], j, end, "".join(reversed(primer_row)), "".join(reversed(text_row))


def find_primer(primer, window, window_start):
    """Best position of a primer on either strand of the window."""
    seq = primer["sequence_5to3"].upper()
    edits, strand, start, end, primer_row, text_row = min(
        (*fit_result[:1], strand, *fit_result[1:])
        for strand, fit_result in (("+", fit(seq, window)), ("-", fit(reverse_complement(seq), window))))
    # the five bases at the 3' end of the primer
    last_five = slice(-5, None) if strand == "+" else slice(0, 5)
    edits_3p5 = sum(a != b for a, b in zip(primer_row[last_five], text_row[last_five]))
    return {"name": primer["primer"], "start": window_start + start + 1, "end": window_start + end, "strand": strand,
            "edits": edits, "edits_3p5": edits_3p5, "aln": f"{primer_row}/{text_row}"}


target = pysam.FastaFile(args.fasta)
window_start = max(0, best["start"] - 1 - args.flank)
window_end = min(target.get_reference_length(best["seq"]), best["end"] + args.flank)
window = target.fetch(best["seq"], window_start, window_end).upper()

with open(args.primers) as fh:
    primers = {row["direction"]: find_primer(row, window, window_start)
               for row in csv.DictReader(fh, delimiter="\t") if row["locus"] == locus}
amplicon_bp = ""
if "F" in primers and "R" in primers:
    pair = (primers["F"], primers["R"])
    amplicon_bp = max(p["end"] for p in pair) - min(p["start"] for p in pair) + 1


# ---- gene models that overlap the locus

def overlapping_genes(gff):
    """Gene names, products, and the number of exons of the first mRNA."""
    genes, products, n_exons = [], [], 0
    first_mrna = None
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[0] != best["seq"]:
                continue
            feature, start, end = fields[2], int(fields[3]), int(fields[4])
            if start > best["end"] or end < best["start"]:
                continue
            attributes = dict(item.split("=", 1) for item in fields[8].split(";") if "=" in item)
            if feature == "gene":
                name = f"({attributes['Name']})" if "Name" in attributes else ""
                genes.append(attributes.get("ID", "") + name)
            elif feature == "mRNA":
                first_mrna = first_mrna or attributes.get("ID")
                products.append(attributes.get("product", ""))
            elif feature == "exon" and first_mrna and attributes.get("Parent") == first_mrna:
                n_exons += 1
    return genes, products, n_exons


genes, products, n_exons = overlapping_genes(args.gff) if args.gff else ([], [], 0)

# ---- output

next_copy = ""
if other_copies:
    copy = other_copies[0]
    next_copy = f"{copy['seq']}:{copy['start']}-{copy['end']} ({copy['mean_pid']}%)"
row = {"locus": locus, "seq": best["seq"], "start": best["start"], "end": best["end"], "strand": best["strand"],
       "n_refs": n_queries, "n_refs_full": best["n_refs_full"], "mean_pid": best["mean_pid"], "copies": n_copies,
       "next_copy": next_copy, "gene": ",".join(dict.fromkeys(genes)), "product": ";".join(dict.fromkeys(products)),
       "exons_in_span": n_exons, "amplicon_bp": amplicon_bp}
for direction in ("F", "R"):
    primer = primers.get(direction)
    row[f"primer_{direction}"] = primer["name"] if primer else ""
    row[f"primer_{direction}_pos"] = f"{primer['start']}-{primer['end']}({primer['strand']})" if primer else ""
    for key in ("edits", "edits_3p5", "aln"):
        row[f"primer_{direction}_{key}"] = primer[key] if primer else ""

with open(f"{locus}.locus.tsv", "w") as out:
    writer = csv.DictWriter(out, list(row), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerow(row)
with open(f"{locus}.bed", "w") as out:
    out.write(f"{best['seq']}\t{best['start'] - 1}\t{best['end']}\t{locus}\t0\t{best['strand']}\n")
print(f"{locus}: {best['seq']}:{best['start']}-{best['end']}({best['strand']}) copies={n_copies} "
      f"pid={best['mean_pid']} primers={[(d, p['edits']) for d, p in primers.items()]}", file=sys.stderr)
