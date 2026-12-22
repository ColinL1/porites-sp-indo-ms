# Comparison

*Porites* sp. Indonesia against the annotated *Porites* genomes at NCBI, with *Acropora millepora* as outgroup. Every
genome gets the same functional annotation before the comparison.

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

```bash
cd plots
mkdir -p data go_enrichment genome_stats orthology domains functional_categories
curl -sSfL -o data/go_2024-11-03.obo https://release.geneontology.org/2024-11-03/ontology/go.obo
FC=../results/Porites_sp_v1_2-no-synt/04_compare/funannotate_compare
Rscript scripts/genome_stats.R          $FC genome_stats/genome_stats                                     # assembly and annotation table
Rscript scripts/orthology_upset.R       $FC orthology/orthology_upset                                     # shared orthogroups
Rscript scripts/go_enrichment.R         $FC go_enrichment/go_enrichment data/go_2024-11-03.obo            # GO enrichment
Rscript scripts/functional_categories.R $FC functional_categories/functional_categories                   # COG, CAZy, MEROPS, TFs
Rscript scripts/domain_counts.R $FC/pfam/pfam.results.csv             domains/pfam_domains                # Pfam domains
Rscript scripts/domain_counts.R $FC/interpro/interproscan.results.csv domains/interpro_domains            # InterPro domains
```
