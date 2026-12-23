#!/usr/bin/env bash
# OMArk 0.5.0 on the proteins of the release.
# usage: omark_release.sh <proteins.fa> <annotation.gff3> <Metazoa.h5> <out folder> [threads, default 32]
# env: Apptainer; the container is downloaded unless OMARK_IMG names a local image file
set -euo pipefail

proteins=$(readlink -f "$1")
gff=$(readlink -f "$2")
database=$(readlink -f "$3")
outdir=$4
threads=${5:-32}
image=${OMARK_IMG:-docker://quay.io/biocontainers/omark:0.5.0--pyhdfd78af_0}

mkdir -p "$outdir"
outdir=$(readlink -f "$outdir")
cd "$outdir"
container=(singularity exec --containall --home "$outdir:$outdir" --pwd "$outdir" -B "$outdir"
           -B "$(dirname "$proteins")" -B "$(dirname "$gff")" -B "$(dirname "$database")" "$image")

"${container[@]}" omamer search --db "$database" --query "$proteins" --out proteins.omamer --nthreads "$threads"

# isoforms: one line per gene, transcript IDs separated by ";"
awk -F'\t' '
!/^#/ && $3 == "mRNA" {
    match($9, /ID=[^;]+/)
    transcript = substr($9, RSTART + 3, RLENGTH - 3)
    match($9, /Parent=[^;]+/)
    gene = substr($9, RSTART + 7, RLENGTH - 7)
    isoforms[gene] = isoforms[gene] (isoforms[gene] ? ";" : "") transcript
}
END { for (gene in isoforms) print isoforms[gene] }
' "$gff" > proteins.splice

mkdir -p omark_out
"${container[@]}" omark -f proteins.omamer -d "$database" -i proteins.splice -o omark_out
ls omark_out/*.sum
