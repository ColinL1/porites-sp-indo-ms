#!/usr/bin/env bash
# BUSCO 6.1.0 on an assembly, in genome mode with an offline lineage dataset.
# usage: busco_stage.sh <assembly.fasta> <BUSCO database folder> <lineage> <name> <out folder> [threads, default 32]
# env: Apptainer; the container is downloaded unless BUSCO_IMG names a local image file
set -euo pipefail

assembly=$(readlink -f "$1")
database=$(readlink -f "$2")
lineage=$3
name=$4
outdir=$5
threads=${6:-32}
image=${BUSCO_IMG:-docker://quay.io/biocontainers/busco:6.1.0--pyhdfd78af_1}

mkdir -p "$outdir"
outdir=$(readlink -f "$outdir")
rundir="$outdir/busco_work_$name"
mkdir -p "$rundir"

singularity exec --containall --home "$rundir:$rundir" --pwd "$rundir" \
    -B "$rundir" -B "$(dirname "$assembly")" -B "$database" "$image" \
    busco -i "$assembly" -m geno -l "$lineage" -c "$threads" -o busco_output --offline --download_path "$database" -f

results="$rundir/busco_output"
prefix="$outdir/$name.$lineage"
cp "$results/run_$lineage/full_table.tsv" "$prefix.full_table.tsv"
cp "$results/short_summary.specific.$lineage.busco_output.txt" "$prefix.short_summary.txt"
cp "$results/short_summary.specific.$lineage.busco_output.json" "$prefix.short_summary.json"
grep -m1 'C:' "$prefix.short_summary.txt"
