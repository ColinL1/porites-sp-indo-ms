# Comparison

*Porites* sp. Indonesia against the annotated *Porites* genomes at NCBI, with *Acropora millepora* as outgroup. Every
genome gets the same functional annotation before the comparison. Extra analysis, not shown in the manuscript figures.

```mermaid
flowchart LR
    subgraph inputs [Inputs]
        direction TB
        new["New genome<br/>and gene models"]
        ncbi["NCBI genomes<br/>and gene models"]
    end
    subgraph models [Gene models]
        direction TB
        prep["Clean-up<br/>(01_prepared)"]
        prot["Proteins<br/>(02_proteins)"]
    end
    subgraph annotation [Functional annotation]
        direction TB
        search["eggNOG, InterProScan, Phobius<br/>(03_functional_annotation)"]
        annotate["funannotate annotate<br/>(03_functional_annotation)"]
    end
    subgraph compare [Comparison]
        direction TB
        ortho["ProteinOrtho"]
        fun["funannotate compare<br/>(04_compare)"]
    end
    inputs --> models --> annotation --> compare
```

In brackets: the folder in `results/Porites_sp_v1_2-no-synt/`. Tools and settings: [SETTINGS.md](SETTINGS.md).

## Run

```bash
nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml \
    --compare_synteny false --outdir results/Porites_sp_v1_2-no-synt
```

The genomes are listed in the params file. Phobius needs a licence and is installed by the user (`phobius_dir`).

## Figures

Run the pipeline first. Then create the [environment](../shared/environment.yml) (once) and activate it:

```bash
conda env create -f ../shared/environment.yml
conda activate porites-sp-indo-ms
```

Each command below makes one figure. Run them from this folder.

### Assembly and annotation statistics

A table, as TSV and Markdown.

```bash
Rscript plots/scripts/genome_stats.R
```

Result: `plots/genome_stats/genome_stats_table.tsv` and `.md`

### Shared orthogroups

```bash
Rscript plots/scripts/orthology_upset.R
```

Result: `plots/orthology/orthology_upset.png` and `.pdf`

### GO enrichment

Downloads the GO release of 2024-11-03.

```bash
Rscript plots/scripts/go_enrichment.R
```

Result: `plots/go_enrichment/go_enrichment.png` and `.pdf`

### Functional categories

COG, CAZy, MEROPS, secreted proteins and transcription factors.

```bash
Rscript plots/scripts/functional_categories.R
```

Result: `plots/functional_categories/functional_categories.png` and `.pdf`

### Pfam domains

```bash
Rscript plots/scripts/domain_counts.R pfam
```

Result: `plots/domains/pfam_domains.png` and `.pdf`

### InterPro domains

```bash
Rscript plots/scripts/domain_counts.R interpro
```

Result: `plots/domains/interpro_domains.png` and `.pdf`
