# Genome assembly and annotation

The genome was assembled and annotated with [GenomeMaker](https://github.com/ColinL1/GenomeMaker) (a
separate repository). This folder holds the run config (`porites_binac2.config`) and the manuscript figures
and tables of the assembly and annotation; `results_v1.2` links to the pipeline's results (not tracked).

## How to run

```bash
ln -s <path>/GenomeMaker/results_v1.2 genome-assembly-annotation/results_v1.2
genome-assembly-annotation/plots/run_all.sh
```

Conda envs and containers used by the figure scripts are listed in the header of `plots/run_all.sh`.

## Outputs

```text
plots/
├── kmer_spectrum/   GenomeScope2 k-mer spectrum (assembly figure, composite_1c)
├── btk/             snail plot (BlobToolKit; every assembly figure version, and standalone)
├── gene_support/    annotation figure: gene-model support, OMArk
├── supplement/      blob plot before contamination filtering
├── mitogenome/      circular map of the mitogenome
└── genome_circos/   circular overview of the genome
```

The assembly figure (candidate versions composite_1a, 1b, 1c) is built in `shared/` by
`shared/scripts/make_composites.R`.
