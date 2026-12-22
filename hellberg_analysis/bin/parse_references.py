#!/usr/bin/env python3
"""GenBank records and Dryad sequences sorted by locus.

Records are assigned to loci by the rules of --rules (pattern in the definition, or accession range); records without
a rule are skipped.

Outputs: <outdir>/<locus>.fa       IDs: accession, or D_<name> for Dryad
         <outdir>/references.tsv   id, locus, source, species, individual, allele, locality, length
"""
import argparse
import collections
import csv
import os
import re
import sys

COLUMNS = ["id", "locus", "source", "species", "individual", "allele", "locality", "length"]
# allele suffix of the isolate names
HELLBERG_LABEL = re.compile(r"(.+?)(a[12])$")
PRADA_LABEL = re.compile(r"(.+?)([a-z])$")

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--gb", nargs="+", required=True, help="source=records.gb")
parser.add_argument("--rules", required=True)
parser.add_argument("--loci", required=True)
parser.add_argument("--dryad_dir")
parser.add_argument("--dryad_files")
parser.add_argument("--dryad_species")
parser.add_argument("--outdir", required=True)
args = parser.parse_args()


def read_table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


loci = [row["locus"] for row in read_table(args.loci)]
rules = read_table(args.rules)
rows = []
sequences = collections.defaultdict(list)   # locus -> [(id, sequence)]
n_skipped = collections.Counter()


def add_reference(seq, **row):
    rows.append({**row, "length": len(seq)})
    sequences[row["locus"]].append((row["id"], seq))


# ---- GenBank

def parse_genbank(path):
    """Accession, definition, source qualifiers and sequence of every record."""
    with open(path) as fh:
        text = fh.read()
    for record in text.split("\n//")[:-1]:
        if "ORIGIN" not in record:
            continue
        accession = re.search(r"^ACCESSION\s+(\S+)", record, re.M).group(1)
        definition = " ".join(re.search(r"^DEFINITION\s+(.*?)\n\S", record, re.M | re.S).group(1).split())
        qualifiers = dict(re.findall(r'/(organism|isolate|strain|clone|geo_loc_name|country)="([^"]+)"', record))
        seq = "".join(re.findall(r"[A-Za-z]+", record.split("ORIGIN", 1)[1])).upper()
        yield accession, definition, qualifiers, seq


def in_accession_range(accession, accession_range):
    """True if e.g. KX123 lies in KX100-KX200."""
    match, low, high = (re.match(r"([A-Z]+)(\d+)", acc) for acc in (accession, *accession_range.split("-")))
    return bool(match) and match.group(1) == low.group(1) and \
        int(low.group(2)) <= int(match.group(2)) <= int(high.group(2))


def locus_of(source, accession, definition):
    for rule in rules:
        if rule["source"] != source:
            continue
        if rule["field"] == "definition" and re.search(rule["pattern"], definition, re.I):
            return rule["locus"]
        if rule["field"] == "accession" and in_accession_range(accession, rule["pattern"]):
            return rule["locus"]
    return None


def species_label(organism):
    """ "Porites cf. lobata" -> "cf_lobata" """
    words = organism.replace(".", "").split()[1:]
    return re.sub(r"[^A-Za-z0-9_]", "", "_".join(words)) or "sp"


def split_label(label, pattern):
    """Individual and allele; the allele is empty for one consensus sequence per individual."""
    match = pattern.match(label)
    return match.groups() if match else (label, "")


for item in args.gb:
    source, path = item.split("=", 1)
    for accession, definition, qualifiers, seq in parse_genbank(path):
        locus = locus_of(source, accession, definition)
        if locus not in loci:
            n_skipped[source] += 1
            continue
        label = qualifiers.get("isolate") or qualifiers.get("strain") or accession
        if locus == "ITS" and qualifiers.get("clone"):
            individual, allele = label, qualifiers["clone"]
        else:
            individual, allele = split_label(label, HELLBERG_LABEL if source.startswith("Hellberg") else PRADA_LABEL)
        add_reference(seq, id=accession, locus=locus, source=source,
                      species=species_label(qualifiers.get("organism", "")), individual=f"{source}_{individual}",
                      allele=allele, locality=qualifiers.get("geo_loc_name") or qualifiers.get("country", ""))

# ---- Dryad: aligned FASTA files, names <species code>_<locality>_...<allele>

if args.dryad_files:
    species_of_code = {row["code"]: row["species"] for row in read_table(args.dryad_species)}
    for entry in read_table(args.dryad_files):
        with open(os.path.join(args.dryad_dir, entry["file"])) as fh:
            records = fh.read().split(">")[1:]
        for record in records:
            header, *lines = record.strip().split("\n")
            name = header.strip()
            code, locality = name.split("_")[:2]
            individual, allele = split_label(name, PRADA_LABEL)
            add_reference("".join(lines).replace("-", "").upper(), id=f"D_{name}", locus=entry["locus"],
                          source=entry["source"], species=species_of_code[code],
                          individual=f"Prada2014_{individual}", allele=allele, locality=locality)

# ---- output

os.makedirs(args.outdir, exist_ok=True)
for locus in loci:
    with open(os.path.join(args.outdir, f"{locus}.fa"), "w") as out:
        for name, seq in sequences[locus]:
            out.write(f">{name}\n{seq}\n")
with open(os.path.join(args.outdir, "references.tsv"), "w") as out:
    writer = csv.DictWriter(out, COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

n_per_locus = collections.Counter((row["locus"], row["source"]) for row in rows)
for (locus, source), n in sorted(n_per_locus.items()):
    print(f"  {locus}\t{source}\t{n}", file=sys.stderr)
print(f"  skipped (no rule): {dict(n_skipped)}", file=sys.stderr)
missing = [locus for locus in loci if not sequences[locus]]
if missing:
    raise SystemExit(f"no reference sequences for: {missing}")
