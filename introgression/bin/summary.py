#!/usr/bin/env python3
"""Table with one row per test (summary/results.tsv), from the result folders of one run."""
import argparse
import csv
import os
import re

from common import by_role, parents, read_references

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--outdir", required=True, help="folder with the result folders")
parser.add_argument("--references", required=True)
parser.add_argument("--target_name", required=True)
args = parser.parse_args()

target = args.target_name
references = read_references(args.references)
parent1, parent2 = parents(references)


def read_text(path):
    with open(f"{args.outdir}/{path}") as handle:
        return handle.read()


def read_table(path):
    with open(f"{args.outdir}/{path}") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def heterozygosity():
    text = read_text("01_heterozygosity/heterozygosity.tsv")
    values = dict(line.split("\t") for line in text.splitlines())
    return (f"{int(values['het_snvs']):,} heterozygous SNVs, {100 * float(values['het_per_bp']):.3f}% of "
            f"{int(values['scaffold_bp']) / 1e6:.1f} Mb; mean depth {float(values['mean_depth']):.2f}x")


def phasing():
    row = next(r for r in read_table("02_phasing/phase_block_stats.tsv") if r["chromosome"] == "ALL")
    return (f"phase-block NG50 {int(row['block_n50']) / 1e3:.1f} kb; {int(row['blocks']):,} blocks; "
            f"{100 * float(row['phased_fraction']):.1f}% of het SNVs phased")


def ancestry():
    text = read_text("04_ancestry_painting/ancestry_summary.txt")
    percent = dict(re.findall(r"^\s+(\S+)\s+\d+\s+\(([\d.]+)%\)", text, re.M))
    p1_fraction = re.search(r"P1_fraction=([\d.]+)", text).group(1)
    n_sites = int(re.search(r"haplotype-resolved call: (\d+)", text).group(1))
    n_blocks = int(re.search(r"resolved sites: (\d+)", text).group(1))
    opposite = re.search(r"block call opposite\s*: (\d+)", text)
    return (f"of {n_sites:,} resolved diagnostic sites: {percent.get('HOM_P2', '0')}% homozygous {parent2}, "
            f"{percent.get('HOM_P1', '0')}% homozygous {parent1}, "
            f"{percent.get('HET_opposite', '0')}% heterozygous opposite (F1 pattern); "
            f"{parent1}-allele fraction {p1_fraction}; "
            f"{opposite.group(1) if opposite else 0} of {n_blocks:,} blocks opposite-haplotype")


def d_statistics():
    parts = []
    for outgroup in by_role(references, "outgroup"):
        row = read_table(f"05_d_statistics/{outgroup}/SETS_BBAA.txt")[0]
        parts.append(f"{outgroup}: D={float(row['Dstatistic']):.3f} Z={float(row['Z-score']):.2f} "
                     f"f4-ratio={float(row['f4-ratio']):.4f}")
    return "; ".join(parts)


def twisst():
    parts = []
    for row in read_table("06_twisst/twisst_summary.tsv"):
        t1, t2, t3 = (float(row[column]) for column in
                      (f"T1_{target}_{parent1}", f"T2_{target}_{parent2}", f"T3_{parent1}_{parent2}"))
        parts.append(f"{row['outgroup']}: T3={t3:.2f} T1={t1:.2f} T2={t2:.2f} (plurality {row['plurality']})")
    return "; ".join(parts)


def twisst_robustness():
    cells = read_table("07_twisst_robustness/robustness_summary.tsv")
    n_t3 = sum(cell["plurality"] == "T3" for cell in cells)
    text = read_text("07_twisst_robustness/context_summary.txt")
    correlations = re.findall(r"^\S+\t([+-][\d.]+)\t([+-][\d.]+)\t([+-][\d.]+)$", text, re.M)
    largest = max(abs(float(r)) for row in correlations for r in row)
    return f"T3 plurality in {n_t3} of {len(cells)} grid cells; max |r| context vs weight {largest:.3f}"


def hyde():
    return "; ".join(f"O={row['outgroup']}: Z={float(row['Zscore']):.1f} p={float(row['Pvalue']):.3g} "
                     f"gamma={float(row['Gamma']):.3f}" for row in read_table("08_hyde/hyde_summary.tsv"))


def pca_admixture():
    text = read_text("09_pca_admixture/pca_distances.txt")
    nearest = re.findall(r"^\s+(\S+)\s+([\d.]+)$", text, re.M)[1:5]
    inside = re.search(r"is (inside|outside)", text).group(1)
    best = min(read_table("09_pca_admixture/admixture_cv.tsv"), key=lambda row: float(row["cv_error"]))
    parent1_species = next(row["species"] for row in references if row["role"] == "parent1")
    return ("nearest centroids (PC1-4): " + ", ".join(f"{name} {distance}" for name, distance in nearest)
            + f"; {inside} the {parent1_species} cluster; ADMIXTURE best K = {best['K']}")


def mitogenome():
    sources = read_table("10_mitogenome/mito_sources.tsv")
    n_used = sum(int(row["length"]) > 0 for row in sources)
    target_length = next(int(row["length"]) for row in sources if row["sample"] == target)
    sister_group = read_text("10_mitogenome/mito_tree_summary.txt").strip().splitlines()[-1]
    return f"{target} mitogenome {target_length:,} bp; {n_used} of {len(sources)} samples in the tree; {sister_group}"


TESTS = [("heterozygosity", heterozygosity, "01_heterozygosity"),
         ("phasing", phasing, "02_phasing"),
         ("ancestry painting", ancestry, "04_ancestry_painting"),
         ("D-statistics", d_statistics, "05_d_statistics"),
         ("Twisst", twisst, "06_twisst"),
         ("Twisst robustness", twisst_robustness, "07_twisst_robustness"),
         ("HyDe", hyde, "08_hyde"),
         ("PCA / ADMIXTURE", pca_admixture, "09_pca_admixture"),
         ("mitogenome", mitogenome, "10_mitogenome")]

os.makedirs(f"{args.outdir}/summary", exist_ok=True)
with open(f"{args.outdir}/summary/results.tsv", "w") as out:
    out.write("test\tresult\tfolder\n")
    for test, describe, folder in TESTS:
        try:
            result = describe()
        except (OSError, KeyError, ValueError, IndexError, StopIteration) as error:
            result = f"not available ({type(error).__name__}: {error})"
        out.write(f"{test}\t{result}\t{folder}\n")
print(read_text("summary/results.tsv"))
