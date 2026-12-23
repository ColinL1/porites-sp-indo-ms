#!/usr/bin/env bash
# BlobToolKit blob plot of the assembly before filtering, 7.5 in wide (blobtk plot, phyla of the best BLAST hits).
# usage: blob_supplement.sh <blobdir> <out prefix>
#        without arguments: the assembly of the release before filtering
# env: porites-sp-indo-ms (rsvg-convert), Apptainer; the container is downloaded unless BTK_IMG names a local image file
set -euo pipefail

if [ $# -eq 0 ]; then
    cd "$(dirname "$0")/../.."
    mkdir -p plots/supplement
    set -- ../data/results_v1.2/03_filtering/blobtools/btk plots/supplement/blob
fi

blobdir=$(readlink -f "$1")
prefix=$2
image=${BTK_IMG:-docker://genomehubs/blobtoolkit:4.4.4}
outdir=$(readlink -f "$(dirname "$prefix")")
name=$(basename "$prefix")

singularity exec --containall -B "$blobdir" -B "$outdir" "$image" \
    blobtk plot -v blob -d "$blobdir" -c bestsumorder_phylum --cat-count 8 -o "$outdir/$name.svg"

# 7.5 in at 96 units (PDF) and 300 pixels (PNG) per inch
rsvg-convert -f pdf -a -w 720 -o "$prefix.pdf" "$prefix.svg"
rsvg-convert -f png -a -w 2250 -o "$prefix.png" "$prefix.svg"
