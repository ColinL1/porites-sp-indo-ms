#!/usr/bin/env python3
"""Sort the GenBank records and Dryad sequences into one reference FASTA per locus.

Writes <outdir>/<locus>.fa (sequence IDs: accession, or D_<name> for Dryad) and references.tsv:
id, locus, source, species, individual, allele, locality, length.
 - species: organism without the genus ("Porites cf. lobata" -> cf_lobata)
 - individual / allele: the isolate or strain without its allele suffix (Hellberg 2016: a1/a2;
   Prada 2014: one trailing letter); allele '' = one diploid consensus sequence (IUPAC codes) per
   individual; ITS clones: allele = clone
Records matching no rule in genbank_rules.tsv are skipped (counted on stderr).
"""
import argparse, collections, csv, os, re, sys

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--gb", nargs="+", required=True, help="source=records.gb")
ap.add_argument("--rules", required=True)
ap.add_argument("--loci", required=True)
ap.add_argument("--dryad_dir")
ap.add_argument("--dryad_files")
ap.add_argument("--dryad_species")
ap.add_argument("--outdir", required=True)
a = ap.parse_args()


def table(path):
    with open(path) as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t")]


loci = [r["locus"] for r in table(a.loci)]
rules = table(a.rules)


def species_label(organism):
    words = organism.replace(".", "").split()[1:]
    return re.sub(r"[^A-Za-z0-9_]", "", "_".join(words)) or "sp"


def acc_in(acc, rng):
    lo, hi = rng.split("-")
    m = re.match(r"([A-Z]+)(\d+)", acc)
    l, h = re.match(r"([A-Z]+)(\d+)", lo), re.match(r"([A-Z]+)(\d+)", hi)
    return m and m.group(1) == l.group(1) and int(l.group(2)) <= int(m.group(2)) <= int(h.group(2))


def parse_gb(path):
    with open(path) as fh:
        txt = fh.read()
    for rec in txt.split("\n//")[:-1]:
        if "ORIGIN" not in rec:
            continue
        acc = re.search(r"^ACCESSION\s+(\S+)", rec, re.M).group(1)
        d = " ".join(re.search(r"^DEFINITION\s+(.*?)\n\S", rec, re.M | re.S).group(1).split())
        q = dict(re.findall(r'/(organism|isolate|strain|clone|geo_loc_name|country)="([^"]+)"', rec))
        seq = "".join(re.findall(r"[A-Za-z]+", rec.split("ORIGIN", 1)[1])).upper()
        yield acc, d, q, seq


rows, seqs = [], collections.defaultdict(list)
skipped = collections.Counter()
for item in a.gb:
    source, path = item.split("=", 1)
    for acc, d, q, seq in parse_gb(path):
        locus = None
        for r in rules:
            if r["source"] != source:
                continue
            if (r["field"] == "definition" and re.search(r["pattern"], d, re.I)) or \
               (r["field"] == "accession" and acc_in(acc, r["pattern"])):
                locus = r["locus"]
                break
        if locus not in loci:
            skipped[source] += 1
            continue
        label = q.get("isolate") or q.get("strain") or acc
        if locus == "ITS" and q.get("clone"):
            ind, allele = label, q["clone"]
        elif source.startswith("Hellberg"):
            m = re.match(r"(.+?)(a[12])$", label)
            ind, allele = (m.group(1), m.group(2)) if m else (label, "")
        else:
            m = re.match(r"(.+?)([a-z])$", label)
            ind, allele = (m.group(1), m.group(2)) if m else (label, "")
        rows.append(dict(id=acc, locus=locus, source=source, species=species_label(q.get("organism", "")),
                         individual=f"{source}_{ind}", allele=allele,
                         locality=q.get("geo_loc_name") or q.get("country", ""), length=len(seq)))
        seqs[locus].append((acc, seq))

if a.dryad_files:
    codes = {r["code"]: r["species"] for r in table(a.dryad_species)}
    for f in table(a.dryad_files):
        with open(os.path.join(a.dryad_dir, f["file"])) as fh:
            recs = fh.read().split(">")[1:]
        for r in recs:
            head, *body = r.strip().split("\n")
            name = head.strip()
            seq = "".join(body).replace("-", "").upper()
            code, loc = name.split("_")[:2]
            m = re.match(r"(.+?)([a-z])$", name)
            ind, allele = (m.group(1), m.group(2)) if m else (name, "")
            sid = "D_" + name
            rows.append(dict(id=sid, locus=f["locus"], source=f["source"], species=codes[code],
                             individual=f"Prada2014_{ind}", allele=allele, locality=loc, length=len(seq)))
            seqs[f["locus"]].append((sid, seq))

os.makedirs(a.outdir, exist_ok=True)
for locus in loci:
    with open(os.path.join(a.outdir, f"{locus}.fa"), "w") as fh:
        for sid, seq in seqs.get(locus, []):
            fh.write(f">{sid}\n{seq}\n")
with open(os.path.join(a.outdir, "references.tsv"), "w") as fh:
    w = csv.DictWriter(fh, ["id", "locus", "source", "species", "individual", "allele", "locality", "length"],
                       delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
c = collections.Counter((r["locus"], r["source"]) for r in rows)
for (locus, source), n in sorted(c.items()):
    print(f"  {locus}\t{source}\t{n}", file=sys.stderr)
print(f"  skipped (no rule): {dict(skipped)}", file=sys.stderr)
missing = [l for l in loci if not seqs.get(l)]
if missing:
    raise SystemExit(f"no reference sequences for: {missing}")
