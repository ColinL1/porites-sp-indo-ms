#!/usr/bin/env bash
# K-mer spectrum with the GenomeScope2 model (k 21, ploidy 2, initial coverage 6): plots/supplement/genomescope.png and
# .pdf, and the plot for shared/scripts/figures/make_figures.R in plots/kmer_spectrum/.
# usage: kmer_spectrum.sh <kmer_db.meryl.hist>
# env: porites-sp-indo-ms, Apptainer; the container is downloaded unless GENOMESCOPE_IMG names a local image file
set -euo pipefail

histogram=$(readlink -f "$1")
image=${GENOMESCOPE_IMG:-docker://quay.io/biocontainers/genomescope2:2.1.0--py313r44hdfd78af_0}
cd "$(dirname "$0")/../.."
mkdir -p plots/supplement plots/kmer_spectrum

genomescope() {   # <out folder> <plot size in pixels>
    singularity exec -B "$PWD" -B "$(dirname "$histogram")" "$image" \
        Rscript plots/scripts/genomescope_curves.R "$histogram" "$1" 21 2 6 "$2"
}
genomescope plots/kmer_spectrum/genomescope_all_reads_v1.1_wide 2750x2330
genomescope plots/kmer_spectrum/genomescope_all_reads_v1.1_noheader 2000x2443

Rscript plots/scripts/genomescope_supplement.R \
    plots/kmer_spectrum/genomescope_all_reads_v1.1_wide/transformed_linear_plot.png plots/supplement/genomescope 5.5
