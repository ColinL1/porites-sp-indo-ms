#!/usr/bin/env python3
"""Locate one marker locus in the target from the BLAST hits of its reference sequences.

Hits (blastn -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue
bitscore qlen') are grouped into regions (same sequence, < --gap bp apart). A region is a copy when at
least --copy_frac of the references align to it over >= --copy_cov of their length; the best region
(highest summed bit score) is the locus. The extracted span is the part of the best region covered by
the reference alignments, in the references' orientation (strand). Primers (if any) are scanned with
gaps allowed in the best region +/- --flank bp; gene models overlapping the span come from the GFF.

Writes <locus>.regions.tsv (all regions), <locus>.locus.tsv (one row) and <locus>.bed.
"""
import argparse, collections, csv, sys
import pysam

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--locus", required=True)
ap.add_argument("--blast", required=True)
ap.add_argument("--fasta", required=True, help="target FASTA (indexed): assembly + mitogenome")
ap.add_argument("--gff")
ap.add_argument("--primers", required=True)
ap.add_argument("--gap", type=int, default=2000)
ap.add_argument("--copy_cov", type=float, default=0.8)
ap.add_argument("--copy_frac", type=float, default=0.5)
ap.add_argument("--flank", type=int, default=500)
a = ap.parse_args()
L = a.locus

hits = collections.defaultdict(list)          # sseqid -> hits
queries = set()
with open(a.blast) as fh:
    for line in fh:
        q, s, pid, ln, mm, go, qs, qe, ss, se, ev, bs, ql = line.split()
        qs, qe, ss, se, ql = map(int, (qs, qe, ss, se, ql))
        queries.add(q)
        hits[s].append(dict(q=q, pid=float(pid), qs=qs, qe=qe, lo=min(ss, se), hi=max(ss, se),
                            strand="+" if ss <= se else "-", bits=float(bs), qlen=ql))
if not queries:
    raise SystemExit(f"{L}: no BLAST hits")

regions = []
for s, hs in hits.items():
    hs.sort(key=lambda h: h["lo"])
    cur = [hs[0]]
    for h in hs[1:]:
        if h["lo"] - max(x["hi"] for x in cur) <= a.gap:
            cur.append(h)
        else:
            regions.append((s, cur)); cur = [h]
    regions.append((s, cur))


def summarize(s, hs):
    byq = collections.defaultdict(list)
    for h in hs:
        byq[h["q"]].append(h)
    cov80, pids = 0, []
    for q, qh in byq.items():
        covered = set()
        for h in qh:
            covered.update(range(h["qs"], h["qe"] + 1))
        if len(covered) / qh[0]["qlen"] >= a.copy_cov:
            cov80 += 1
        pids.append(max(qh, key=lambda h: h["bits"])["pid"])
    strand = collections.Counter(h["strand"] for h in hs).most_common(1)[0][0]
    return dict(seq=s, start=min(h["lo"] for h in hs), end=max(h["hi"] for h in hs), strand=strand,
                n_refs=len(byq), n_refs_full=cov80, mean_pid=round(sum(pids) / len(pids), 2),
                bits=round(sum(max(x["bits"] for x in qh) for qh in byq.values()), 1))


regs = sorted((summarize(s, hs) for s, hs in regions), key=lambda r: -r["bits"])
nq = len(queries)
for r in regs:
    r["copy"] = "yes" if r["n_refs_full"] >= a.copy_frac * nq else "no"
cols = ["seq", "start", "end", "strand", "n_refs", "n_refs_full", "mean_pid", "bits", "copy"]
with open(f"{L}.regions.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in regs:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
best = regs[0]
copies = sum(r["copy"] == "yes" for r in regs)
others = [r for r in regs[1:] if r["copy"] == "yes"]

# ---- primers: whole primer vs a substring of the region, unit edit costs
COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")
rc = lambda x: x.translate(COMP)[::-1]
fa = pysam.FastaFile(a.fasta)


def fit(p, t):
    n, m = len(p), len(t)
    prev = [0] * (m + 1)
    D = [prev]
    for i in range(1, n + 1):
        row = [i] + [0] * m
        for j in range(1, m + 1):
            row[j] = min(prev[j - 1] + (p[i - 1] != t[j - 1]), prev[j] + 1, row[j - 1] + 1)
        D.append(row); prev = row
    j = min(range(m + 1), key=lambda k: D[n][k]); end = j
    pa, ta, i = [], [], n
    while i > 0:
        if j > 0 and D[i][j] == D[i - 1][j - 1] + (p[i - 1] != t[j - 1]):
            pa.append(p[i - 1]); ta.append(t[j - 1]); i -= 1; j -= 1
        elif D[i][j] == D[i - 1][j] + 1:
            pa.append(p[i - 1]); ta.append("-"); i -= 1
        else:
            pa.append("-"); ta.append(t[j - 1]); j -= 1
    return D[n][end], j, end, "".join(reversed(pa)), "".join(reversed(ta))


with open(a.primers) as fh:
    primers = [r for r in csv.DictReader(fh, delimiter="\t") if r["locus"] == L]
lo = max(0, best["start"] - 1 - a.flank)
hi = min(fa.get_reference_length(best["seq"]), best["end"] + a.flank)
win = fa.fetch(best["seq"], lo, hi).upper()
pr = {}
for p in primers:
    seq = p["sequence_5to3"].upper()
    res = []
    for strand, ps in (("+", seq), ("-", rc(seq))):
        cost, st, en, pa, ta = fit(ps, win)
        res.append((cost, strand, st, en, pa, ta))
    cost, strand, st, en, pa, ta = min(res)
    # mismatches / gaps among the 5 bases at the primer's 3' end
    cols3 = range(len(pa) - 5, len(pa)) if strand == "+" else range(0, 5)
    end3 = sum(pa[k] != ta[k] for k in cols3)
    pr[p["direction"]] = dict(name=p["primer"], start=lo + st + 1, end=lo + en, strand=strand, edits=cost,
                              edits_3p5=end3, aln=f"{pa}/{ta}")
amplicon = ""
if "F" in pr and "R" in pr:
    amplicon = max(pr["F"]["end"], pr["R"]["end"]) - min(pr["F"]["start"], pr["R"]["start"]) + 1

# ---- gene models overlapping the span
genes, products, exons = [], [], 0
if a.gff:
    first_mrna = None
    with open(a.gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != best["seq"] or int(f[3]) > best["end"] or int(f[4]) < best["start"]:
                continue
            attr = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            if f[2] == "gene":
                genes.append(attr.get("ID", "") + (f"({attr['Name']})" if "Name" in attr else ""))
            elif f[2] == "mRNA":
                first_mrna = first_mrna or attr.get("ID")
                products.append(attr.get("product", ""))
            elif f[2] == "exon" and first_mrna and attr.get("Parent") == first_mrna:
                exons += 1

row = dict(locus=L, seq=best["seq"], start=best["start"], end=best["end"], strand=best["strand"], n_refs=nq,
           n_refs_full=best["n_refs_full"], mean_pid=best["mean_pid"], copies=copies,
           next_copy=(f"{others[0]['seq']}:{others[0]['start']}-{others[0]['end']} ({others[0]['mean_pid']}%)"
                      if others else ""),
           gene=",".join(dict.fromkeys(genes)), product=";".join(dict.fromkeys(products)),
           exons_in_span=exons, amplicon_bp=amplicon)
for d in ("F", "R"):
    p = pr.get(d)
    row[f"primer_{d}"] = p["name"] if p else ""
    row[f"primer_{d}_pos"] = f"{p['start']}-{p['end']}({p['strand']})" if p else ""
    row[f"primer_{d}_edits"] = p["edits"] if p else ""
    row[f"primer_{d}_edits_3p5"] = p["edits_3p5"] if p else ""
    row[f"primer_{d}_aln"] = p["aln"] if p else ""
with open(f"{L}.locus.tsv", "w") as fh:
    w = csv.DictWriter(fh, list(row), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerow(row)
with open(f"{L}.bed", "w") as fh:
    fh.write(f"{best['seq']}\t{best['start'] - 1}\t{best['end']}\t{L}\t0\t{best['strand']}\n")
print(f"{L}: {best['seq']}:{best['start']}-{best['end']}({best['strand']}) copies={copies} "
      f"pid={best['mean_pid']} primers={[(d, pr[d]['edits']) for d in pr]}", file=sys.stderr)
