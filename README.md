# Genome of *Porites* sp. Indonesia

[![Nextflow](static/badges/nextflow.svg)](https://www.nextflow.io/)
[![run with apptainer](static/badges/apptainer.svg)](https://apptainer.org/)
[![License: MIT](static/badges/license.svg)](LICENSE)

Code for the analyses in *A high-quality reference genome for a previously unrecognised Porites lineage from the
Indonesian Coral Triangle*.

## Workflow

```mermaid
flowchart LR
    subgraph data [Data]
        direction TB
        reads["Nanopore and<br/>RNA-seq reads"]
        ncbi["NCBI genomes<br/>and markers"]
    end
    subgraph genome [Genome]
        maker["Assembly and annotation<br/>(genome-assembly-annotation)"]
    end
    subgraph analyses [Analyses]
        direction TB
        comparison["Genome comparison<br/>(comparison)"]
        tree["Species tree<br/>(species_tree)"]
        introgression["Hybridisation tests<br/>(introgression)"]
        hellberg["Marker network<br/>(hellberg_analysis)"]
    end
    subgraph figures [Figures]
        composites["Multi-panel figures<br/>(shared)"]
    end
    data --> genome --> analyses --> figures
```

Each folder has its own README:
[genome-assembly-annotation](genome-assembly-annotation/README.md), [comparison](comparison/README.md),
[species_tree](species_tree/README.md), [introgression](introgression/README.md),
[hellberg_analysis](hellberg_analysis/README.md), [shared](shared/README.md).

## Data

| Data | Accession |
| --- | --- |
| Genome assembly and annotation (v1.2) | GenBank JCHOSV000000000, locus tag prefix ADA42R |
| Nanopore reads | SRA SRR41887536 |
| RNA-seq reads | SRA SRR41887657 to SRR41887717 |
| BioProjects | PRJNA1548328 (genome), PRJNA1290116 (RNA-seq) |
| BioSample | SAMN49911241, isolate ID_GA_Por_15 |

## Quick start

You need [Nextflow](https://www.nextflow.io/) 25.10 or later, [Apptainer](https://apptainer.org/) and conda.

1. Put the input data in [data/](data/README.md).
2. Run the pipeline of an analysis, as described in its README.
3. Create the figure environment with `conda env create -f shared/environment.yml` and run the figure commands of that
   README.

## Manuscript figures and tables

The supplementary figures, tables and data are in [supplementary/](supplementary/README.md). The figures and tables of
the main text are made with the commands in [shared/README.md](shared/README.md):

| | File | Made from |
| --- | --- | --- |
| Figure 1 | `shared/figures/Figure_1_genome_assembly` | [colony photo](static/photos/Porites_sp_indonesia_colony_ID_GA_Por_15_P9073419.jpg) (A), genome-assembly-annotation (B) |
| Figure 2 | `shared/figures/Figure_2_phylogeny` | hellberg_analysis (A), species_tree (B) |
| Figure 3 | `shared/figures/Figure_3_introgression` | introgression |
| Table 1 | `shared/tables/Table_1_assembly` | genome-assembly-annotation |
| Table 2 | `shared/tables/Table_2_annotation` | genome-assembly-annotation |

## Citation

Colin L., Forcioli D., Manns H., Seifert A., Himawan M. R., Voolstra C. R. A high-quality reference genome for a previously unrecognised *Porites* lineage from the Indonesian Coral Triangle. Manuscript in preparation.

To cite the code, see [CITATION.cff](CITATION.cff).

## License

[MIT](LICENSE)
