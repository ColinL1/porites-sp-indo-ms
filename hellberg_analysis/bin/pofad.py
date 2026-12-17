#!/usr/bin/env python3
"""POFAD multi-locus distances between individuals (Joly & Bruneau 2006), as in Hellberg et al. 2016.

Per locus (one PRANK alignment each):
  1. alleles: an individual's sequences from references.tsv (id -> individual); one sequence = homozygous
     (used twice); the target's two are <name>_h1 / <name>_h2. More than two: the first two, with a warning.
  2. allele distances: p-distance with simple indel coding (Simmons & Ochoterena 2000): each distinct gap
     (start, end) is one extra character (1 = has exactly that gap, 0 = bases over the whole span, missing if a
     longer gap covers it partly), so a run of gaps counts as one change. Leading and trailing gaps are missing.
     Base columns are compared where both sequences have a base; IUPAC codes count as a match when they share
     a base. distance = (differing bases + differing indel characters) / (compared bases + compared indels).
  3. individual distances: the allele pairing with the smaller mean distance, min((d11 + d22), (d12 + d21)) / 2.
Sample labels: GenBank labels of one Hellberg et al. 2016 individual differ between loci. Merged when unambiguous:
stray characters removed ("Gal1`075" -> "Gal1075"), and a digits-only label joined to the one label of the same
species and locality that is letters + the same digits ("1036" -> "Gal1036"). Individuals typed at fewer than
--min_loci loci after that are left out (listed in the log).
Combined: each locus matrix divided by its largest value (POFAD "standardized"), then averaged over the loci both
individuals have. The raw (unstandardized) average is written too.

Writes pofad_standardized.tsv, pofad_raw.tsv (square matrices), pofad_standardized.nex (SplitsTree distances),
pofad_individuals.tsv (species, locality, loci per individual), pofad_target.tsv (target vs every species) and
pofad_separation.tsv (nearest-neighbour distances: the target vs every reference individual).
"""
import argparse, collections, csv, itertools, os, re, statistics, sys

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--alns", nargs="+", required=True, help="<locus>.best.fas")
ap.add_argument("--meta", required=True, help="references.tsv")
ap.add_argument("--name", required=True)
ap.add_argument("--min_loci", type=int, default=3)
a = ap.parse_args()

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "K": "GT", "M": "AC", "S": "CG",
         "W": "AT", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG"}


def read_fasta(path):
    out = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = []
            elif name:
                out[name].append(line.upper())
    return {n: "".join(s) for n, s in out.items()}


def encode(seqs):
    """Base columns ('?' = missing: terminal gaps, N) and simple indel characters per sequence."""
    cols, gaps = {}, {}
    for n, s in seqs.items():
        s = s.replace("N", "?")
        first = next((i for i, c in enumerate(s) if c != "-"), len(s))
        last = next((i for i in range(len(s) - 1, -1, -1) if s[i] != "-"), -1)
        s = "?" * first + s[first:last + 1] + "?" * (len(s) - last - 1)
        cols[n] = s
        runs, i = [], 0
        while i < len(s):
            if s[i] == "-":
                j = i
                while j < len(s) and s[j] == "-":
                    j += 1
                runs.append((i, j))
                i = j
            else:
                i += 1
        gaps[n] = set(runs)
    intervals = sorted(set().union(*gaps.values()))
    sic = {}
    for n, s in cols.items():
        states = []
        for st, en in intervals:
            span = s[st:en]
            if (st, en) in gaps[n]:
                states.append("1")
            elif "?" in span:
                states.append("?")
            elif "-" not in span:
                states.append("0")
            else:
                states.append("?")      # covered partly by another gap
        sic[n] = "".join(states)
    return cols, sic


def pdist(x, y, sx, sy):
    diff = comp = 0
    for c1, c2 in zip(x, y):
        if c1 in "?-" or c2 in "?-":
            continue
        b1, b2 = IUPAC.get(c1), IUPAC.get(c2)
        if b1 is None or b2 is None:
            continue
        comp += 1
        diff += not (set(b1) & set(b2))
    for c1, c2 in zip(sx, sy):
        if c1 != "?" and c2 != "?":
            comp += 1
            diff += c1 != c2
    return diff / comp if comp else None


with open(a.meta) as fh:
    meta = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def label(r):
    return re.sub(r"[^A-Za-z0-9]", "", r["individual"].split("_", 1)[-1])


labels = {}
for r in meta.values():
    labels.setdefault((r["species"], r["locality"]), set()).add(label(r))
alias = {}
for (sp, loc), labs in labels.items():
    for lab in labs:
        if lab.isdigit():
            hit = [x for x in labs if x != lab and re.fullmatch(r"[A-Za-z]+" + lab, x)]
            if len(hit) == 1:
                alias[sp, lab] = hit[0]
                print(f"  label {sp} {lab} -> {hit[0]}", file=sys.stderr)


def individual(sid):
    if sid.startswith(a.name + "_h") or sid == a.name:
        return a.name
    r = meta[sid]
    lab = label(r)
    return f"{r['species']}_{alias.get((r['species'], lab), lab)}"


info = {a.name: dict(species="target", locality="Indonesia")}
per_locus = {}
for path in a.alns:
    locus = os.path.basename(path).split(".")[0]
    seqs = read_fasta(path)
    cols, sic = encode(seqs)
    alleles = {}
    for sid in seqs:
        ind = individual(sid)
        alleles.setdefault(ind, []).append(sid)
        if ind != a.name:
            info.setdefault(ind, dict(species=meta[sid]["species"], locality=meta[sid]["locality"]))
    for ind, ids in alleles.items():
        if len(ids) > 2:
            print(f"  {locus} {ind}: {len(ids)} sequences, first two used ({','.join(ids)})", file=sys.stderr)
            alleles[ind] = ids[:2]
        elif len(ids) == 1:
            alleles[ind] = ids * 2
    dmat = {}
    for i1, i2 in itertools.combinations(sorted(alleles), 2):
        (x1, x2), (y1, y2) = alleles[i1], alleles[i2]
        d = {}
        for p, q in ((x1, y1), (x2, y2), (x1, y2), (x2, y1)):
            d[p, q] = pdist(cols[p], cols[q], sic[p], sic[q])
        pairs = [(d[x1, y1], d[x2, y2]), (d[x1, y2], d[x2, y1])]
        pairs = [(u + v) / 2 for u, v in pairs if u is not None and v is not None]
        if pairs:
            dmat[i1, i2] = dmat[i2, i1] = min(pairs)
    per_locus[locus] = (set(alleles), dmat)
    print(f"  {locus}: {len(alleles)} individuals, {len(cols[next(iter(cols))])} columns, "
          f"{len(sic[next(iter(sic))])} indel characters", file=sys.stderr)

typed = collections.Counter(i for l in per_locus for i in per_locus[l][0])
dropped = sorted(i for i in info if typed[i] < a.min_loci)
for i in dropped:
    print(f"  left out (typed at {typed[i]} loci): {i}", file=sys.stderr)
    del info[i]
inds = sorted(info, key=lambda i: (info[i]["species"] != "target", info[i]["species"], i))
loci = sorted(per_locus)
mx = {l: max(per_locus[l][1].values()) or 1.0 for l in loci}


def combined(i, j, standardize):
    v = [per_locus[l][1][i, j] / (mx[l] if standardize else 1.0) for l in loci if (i, j) in per_locus[l][1]]
    return (sum(v) / len(v), len(v)) if v else (None, 0)


mats = {}
for tag, std in (("standardized", True), ("raw", False)):
    m = {(i, j): (0.0 if i == j else combined(i, j, std)[0]) for i in inds for j in inds}
    missing = sorted({i for (i, j), v in m.items() if v is None})
    if missing:
        sys.exit(f"no shared locus for some pairs, e.g. {missing[:5]}")
    mats[tag] = m
    with open(f"pofad_{tag}.tsv", "w") as fh:
        fh.write("\t".join(["individual"] + inds) + "\n")
        for i in inds:
            fh.write("\t".join([i] + [f"{m[i, j]:.6f}" for j in inds]) + "\n")

m = mats["standardized"]
with open("pofad_standardized.nex", "w") as fh:
    fh.write(f"#NEXUS\nBEGIN taxa;\n  DIMENSIONS ntax={len(inds)};\n  TAXLABELS {' '.join(inds)};\nEND;\n")
    fh.write(f"BEGIN distances;\n  DIMENSIONS ntax={len(inds)};\n  FORMAT labels=left diagonal triangle=both;\n"
             "  MATRIX\n")
    for i in inds:
        fh.write(f"  {i} " + " ".join(f"{m[i, j]:.6f}" for j in inds) + "\n")
    fh.write("  ;\nEND;\n")

with open("pofad_individuals.tsv", "w") as fh:
    fh.write("individual\tspecies\tlocality\tn_loci\tloci\n")
    for i in inds:
        have = [l for l in loci if i in per_locus[l][0]]
        fh.write(f"{i}\t{info[i]['species']}\t{info[i]['locality']}\t{len(have)}\t{','.join(have)}\n")

# target vs each species; within-species distances for comparison
species = sorted({info[i]["species"] for i in inds} - {"target"})
refs = [i for i in inds if i != a.name]
with open("pofad_target.tsv", "w") as fh:
    fh.write("species\tn\ttarget_min\ttarget_mean\twithin_mean\twithin_max\tnearest_individual\n")
    rows = []
    for sp in species:
        mem = [i for i in refs if info[i]["species"] == sp]
        d = {i: m[a.name, i] for i in mem}
        w = [m[x, y] for x, y in itertools.combinations(mem, 2)]
        near = min(d, key=d.get)
        rows.append((min(d.values()), sp, len(mem), statistics.mean(d.values()),
                     statistics.mean(w) if w else None, max(w) if w else None, near))
    for dmin, sp, n, dmean, wm, wx, near in sorted(rows):
        f = lambda v: "NA" if v is None else f"{v:.4f}"
        fh.write(f"{sp}\t{n}\t{dmin:.4f}\t{dmean:.4f}\t{f(wm)}\t{f(wx)}\t{near}\n")

# nearest neighbours: is the target farther from everyone than reference individuals are from each other?
with open("pofad_separation.tsv", "w") as fh:
    fh.write("individual\tspecies\tnn_any\tnn_any_individual\tnn_same_species\tnn_other_species\n")
    for i in inds:
        others = [j for j in inds if j != i]
        nn = min(others, key=lambda j: m[i, j])
        same = [m[i, j] for j in others if info[j]["species"] == info[i]["species"]]
        diff = [m[i, j] for j in others if info[j]["species"] != info[i]["species"] and j != a.name]
        f = lambda v: f"{min(v):.4f}" if v else "NA"
        fh.write(f"{i}\t{info[i]['species']}\t{m[i, nn]:.4f}\t{nn}\t{f(same)}\t{f(diff)}\n")
nn_t = min(m[a.name, j] for j in refs)
nn_r = [min(m[i, j] for j in refs if j != i) for i in refs]
rank = sum(v >= nn_t for v in nn_r)
print(f"target nearest-neighbour distance {nn_t:.4f}; {rank} of {len(nn_r)} reference individuals have a "
      f"nearest neighbour at least as far", file=sys.stderr)
