#!/usr/bin/env python3
"""POFAD distances between individuals over several loci (Joly & Bruneau 2006), as in Hellberg et al. 2016.

alleles:      the two sequences of an individual at a locus; a single sequence counts twice
sequences:    p-distance with simple indel coding (Simmons & Ochoterena 2000): differing characters / compared
              characters. Characters are the alignment columns with a base in both sequences (IUPAC codes match if they
              share a base) and one presence/absence character per distinct gap. Terminal gaps are missing data.
individuals:  mean distance of the allele pairing with the smaller mean
combined:     mean over the loci both individuals have, each locus divided by its largest distance ("standardized") or
              not ("raw")

GenBank labels of one individual can differ between loci. Characters other than letters and digits are removed, and a
label of digits only is joined to the one label of the same species and locality with letters + these digits.

Outputs: pofad_standardized.tsv, pofad_raw.tsv   square matrices
         pofad_standardized.nex                  the same for SplitsTree
         pofad_individuals.tsv                   species, locality and loci of every individual
         pofad_target.tsv                        distance of the target to every species
         pofad_separation.tsv                    nearest neighbours of every individual
"""
import argparse
import collections
import csv
import itertools
import os
import re
import statistics
import sys

IUPAC = {code: set(bases) for code, bases in {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "K": "GT", "M": "AC", "S": "CG",
    "W": "AT", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG"}.items()}
MISSING = "?"

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--alns", nargs="+", required=True, help="<locus>.best.fas")
parser.add_argument("--meta", required=True, help="references.tsv")
parser.add_argument("--name", required=True, help="name of the target; its alleles are <name>_h1 and <name>_h2")
parser.add_argument("--min_loci", type=int, default=3, help="loci an individual needs")
args = parser.parse_args()
target = args.name


def log(message):
    print(message, file=sys.stderr)


# ---- distance between two sequences

def read_fasta(path):
    seqs = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line.upper())
    return {name: "".join(parts) for name, parts in seqs.items()}


def mask_terminal_gaps(seq):
    seq = seq.replace("N", MISSING)
    without_start = seq.lstrip("-")
    core = without_start.rstrip("-")
    n_start = len(seq) - len(without_start)
    return MISSING * n_start + core + MISSING * (len(seq) - n_start - len(core))


def indel_state(seq, own_gaps, gap):
    """1: the sequence has exactly this gap; 0: it has bases over the whole gap; ?: anything else."""
    if gap in own_gaps:
        return "1"
    span = seq[slice(*gap)]
    return MISSING if MISSING in span or "-" in span else "0"


def encode(seqs):
    """Alignment columns and indel characters of every sequence."""
    columns = {name: mask_terminal_gaps(seq) for name, seq in seqs.items()}
    gaps = {name: {match.span() for match in re.finditer("-+", seq)} for name, seq in columns.items()}
    all_gaps = sorted(set().union(*gaps.values()))
    indels = {name: "".join(indel_state(seq, gaps[name], gap) for gap in all_gaps) for name, seq in columns.items()}
    return columns, indels


def sequence_distance(columns1, columns2, indels1, indels2):
    n_compared = n_different = 0
    for a, b in zip(columns1, columns2):
        if a in IUPAC and b in IUPAC:
            n_compared += 1
            n_different += IUPAC[a].isdisjoint(IUPAC[b])
    for a, b in zip(indels1, indels2):
        if a != MISSING and b != MISSING:
            n_compared += 1
            n_different += a != b
    return n_different / n_compared if n_compared else None


# ---- individuals

with open(args.meta) as fh:
    meta = {row["id"]: row for row in csv.DictReader(fh, delimiter="\t")}


def clean_label(row):
    return re.sub(r"[^A-Za-z0-9]", "", row["individual"].split("_", 1)[-1])


def find_aliases():
    """{(species, label of digits only): full label}"""
    labels_at = collections.defaultdict(set)
    for row in meta.values():
        labels_at[row["species"], row["locality"]].add(clean_label(row))
    aliases = {}
    for (species, _locality), labels in labels_at.items():
        for label in filter(str.isdigit, labels):
            full_labels = [other for other in labels if re.fullmatch("[A-Za-z]+" + label, other)]
            if len(full_labels) == 1:
                aliases[species, label] = full_labels[0]
                log(f"  label {species} {label} -> {full_labels[0]}")
    return aliases


aliases = find_aliases()


def individual_of(seq_id):
    if seq_id == target or seq_id.startswith(target + "_h"):
        return target
    row = meta[seq_id]
    label = clean_label(row)
    return f"{row['species']}_{aliases.get((row['species'], label), label)}"


# ---- distances between individuals at one locus

def alleles_by_individual(seqs, locus):
    alleles = collections.defaultdict(list)
    for seq_id in seqs:
        alleles[individual_of(seq_id)].append(seq_id)
    for individual, ids in alleles.items():
        if len(ids) > 2:
            log(f"  {locus} {individual}: {len(ids)} sequences, first two used ({','.join(ids)})")
        alleles[individual] = (ids * 2)[:2] if len(ids) == 1 else ids[:2]
    return alleles


def locus_distances(alleles, columns, indels):
    distances = {}
    for ind1, ind2 in itertools.combinations(sorted(alleles), 2):
        def allele_distance(i, j):
            a, b = alleles[ind1][i], alleles[ind2][j]
            return sequence_distance(columns[a], columns[b], indels[a], indels[b])

        pairings = [(allele_distance(0, 0), allele_distance(1, 1)), (allele_distance(0, 1), allele_distance(1, 0))]
        means = [sum(pairing) / 2 for pairing in pairings if None not in pairing]
        if means:
            distances[ind1, ind2] = distances[ind2, ind1] = min(means)
    return distances


info = {target: {"species": "target", "locality": "Indonesia"}}
typed_at = {}      # locus -> individuals
distances_at = {}  # locus -> {(individual, individual): distance}
for path in args.alns:
    locus = os.path.basename(path).split(".")[0]
    seqs = read_fasta(path)
    columns, indels = encode(seqs)
    alleles = alleles_by_individual(seqs, locus)
    for individual, (first_id, _second_id) in alleles.items():
        if individual != target:
            info.setdefault(individual, {key: meta[first_id][key] for key in ("species", "locality")})
    typed_at[locus] = set(alleles)
    distances_at[locus] = locus_distances(alleles, columns, indels)
    log(f"  {locus}: {len(alleles)} individuals, {len(next(iter(columns.values())))} columns, "
        f"{len(next(iter(indels.values())))} indel characters")

loci = sorted(typed_at)
n_loci = collections.Counter(individual for typed in typed_at.values() for individual in typed)
for individual in sorted(info):
    if n_loci[individual] < args.min_loci:
        log(f"  left out (typed at {n_loci[individual]} loci): {individual}")
        del info[individual]
individuals = sorted(info, key=lambda i: (i != target, info[i]["species"], i))


# ---- distances over all loci

def combined_matrix(standardize):
    divisor = {locus: (max(distances_at[locus].values()) or 1.0) if standardize else 1.0 for locus in loci}
    matrix = {(individual, individual): 0.0 for individual in individuals}
    for pair in itertools.permutations(individuals, 2):
        values = [distances_at[locus][pair] / divisor[locus] for locus in loci if pair in distances_at[locus]]
        if not values:
            sys.exit(f"no shared locus: {pair[0]} and {pair[1]}")
        matrix[pair] = sum(values) / len(values)
    return matrix


def matrix_row(matrix, individual):
    return [f"{matrix[individual, other]:.6f}" for other in individuals]


def write_matrix(path, matrix):
    with open(path, "w") as out:
        out.write("\t".join(["individual"] + individuals) + "\n")
        for individual in individuals:
            out.write("\t".join([individual] + matrix_row(matrix, individual)) + "\n")


def write_nexus(path, matrix):
    n = len(individuals)
    with open(path, "w") as out:
        out.write(f"#NEXUS\nBEGIN taxa;\n  DIMENSIONS ntax={n};\n  TAXLABELS {' '.join(individuals)};\nEND;\n")
        out.write(f"BEGIN distances;\n  DIMENSIONS ntax={n};\n  FORMAT labels=left diagonal triangle=both;\n  MATRIX\n")
        for individual in individuals:
            out.write(f"  {individual} {' '.join(matrix_row(matrix, individual))}\n")
        out.write("  ;\nEND;\n")


distance = combined_matrix(standardize=True)
write_matrix("pofad_standardized.tsv", distance)
write_matrix("pofad_raw.tsv", combined_matrix(standardize=False))
write_nexus("pofad_standardized.nex", distance)

with open("pofad_individuals.tsv", "w") as out:
    out.write("individual\tspecies\tlocality\tn_loci\tloci\n")
    for individual in individuals:
        own_loci = [locus for locus in loci if individual in typed_at[locus]]
        out.write(f"{individual}\t{info[individual]['species']}\t{info[individual]['locality']}\t{len(own_loci)}\t"
                  f"{','.join(own_loci)}\n")


# ---- target against every species

def format_distance(value):
    return "NA" if value is None else f"{value:.4f}"


references = [individual for individual in individuals if individual != target]
species_rows = []
for species in sorted({info[individual]["species"] for individual in references}):
    members = [individual for individual in references if info[individual]["species"] == species]
    to_target = {member: distance[target, member] for member in members}
    within = [distance[pair] for pair in itertools.combinations(members, 2)]
    species_rows.append((min(to_target.values()), species, len(members), statistics.mean(to_target.values()),
                         statistics.mean(within) if within else None, max(within, default=None),
                         min(to_target, key=to_target.get)))
with open("pofad_target.tsv", "w") as out:
    out.write("species\tn\ttarget_min\ttarget_mean\twithin_mean\twithin_max\tnearest_individual\n")
    for target_min, species, n, target_mean, within_mean, within_max, nearest in sorted(species_rows):
        out.write(f"{species}\t{n}\t{target_min:.4f}\t{target_mean:.4f}\t{format_distance(within_mean)}\t"
                  f"{format_distance(within_max)}\t{nearest}\n")

# ---- nearest neighbours

with open("pofad_separation.tsv", "w") as out:
    out.write("individual\tspecies\tnn_any\tnn_any_individual\tnn_same_species\tnn_other_species\n")
    for individual in individuals:
        species = info[individual]["species"]
        others = [other for other in individuals if other != individual]
        nearest = min(others, key=lambda other: distance[individual, other])
        same_species = [distance[individual, other] for other in others if info[other]["species"] == species]
        other_species = [distance[individual, other] for other in others
                         if info[other]["species"] != species and other != target]
        out.write(f"{individual}\t{species}\t{distance[individual, nearest]:.4f}\t{nearest}\t"
                  f"{format_distance(min(same_species, default=None))}\t"
                  f"{format_distance(min(other_species, default=None))}\n")


def nearest_reference(individual):
    return min(distance[individual, other] for other in references if other != individual)


target_nearest = nearest_reference(target)
n_as_far = sum(nearest_reference(individual) >= target_nearest for individual in references)
log(f"target nearest-neighbour distance {target_nearest:.4f}; {n_as_far} of {len(references)} reference individuals "
    f"have a nearest neighbour at least as far")
