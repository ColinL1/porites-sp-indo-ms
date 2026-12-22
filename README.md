# Porites sp. Indonesia: genome assembly and annotation

[![Nextflow](static/badges/nextflow.svg)](https://www.nextflow.io/)
[![run with apptainer](static/badges/apptainer.svg)](https://apptainer.org/)
[![License: MIT](static/badges/license.svg)](LICENSE)

Analyses for the manuscript:

> Colin L., Forcioli D., Manns H., Seifert A., Himawan M. R., Voolstra C. R. A high-quality reference genome for a previously unrecognised *Porites* lineage from the Indonesian Coral Triangle. Manuscript in preparation.

| | |
| --- | --- |
| Organism | *Porites* sp. Indonesia (NCBI taxid 3903096), isolate ID_GA_Por_15 |
| BioProject / BioSample | PRJNA1548328 / SAMN49911241 |
| Genome assembly and annotation | GenBank JCHOSV000000000 (locus tag prefix ADA42R) |
| Oxford Nanopore reads | SRA SRR41887536 (BioProject PRJNA1548328) |
| RNA-seq reads (annotation) | SRA SRR41887657 to SRR41887717 (BioProject PRJNA1290116) |
| Assembly release | v1.2 |

The genome was assembled and annotated from Oxford Nanopore reads using the
[GenomeMaker](https://github.com/ColinL1/GenomeMaker) pipeline; run settings and figure code are in
[genome-assembly-annotation](genome-assembly-annotation/). The analyses below place the assembly in a
comparative and evolutionary context.

## Analyses

| Folder | Aim | Methods |
| --- | --- | --- |
| [comparison](comparison/) | Comparative assessment of assembly and annotation quality against published *Porites* genomes | Annotated NCBI *Porites* genomes, with *Acropora millepora* as outgroup, re-annotated with the same functional annotation workflow and compared using `funannotate compare` |
| [species_tree](species_tree/) | Phylogenetic placement within *Porites* | Single-copy BUSCO orthologs analysed by concatenated maximum likelihood (IQ-TREE) and multispecies coalescent (ASTRAL-IV) inference, rooted on *Acropora muricata* |
| [introgression](introgression/) | Test for hybrid origin from *P. lobata* and *P. harrisoni* | Phased heterozygous variants with ancestry painting, D-statistics, topology weighting (Twisst), HyDe, PCA/ADMIXTURE and mitogenome phylogeny, using *P. lutea*, *P. evermanni*, *P. rus*, *P. divaricata*, *P. cylindrica* and *P. australiensis* as outgroups |
| [hellberg_analysis](hellberg_analysis/) | Placement among the *Porites* species of Hellberg et al. 2016 | Their five single-copy nuclear markers with the new genome added: PRANK alignments, gene trees (RAxML-NG), POFAD distances and NeighborNet |

The introgression analyses use the *P. lobata* and *P. harrisoni* genomes from the species tree
dataset together with the new assembly. The comparison is independent of both.

Each folder contains its own README describing inputs, parameters and execution.

## Running

Requirements: Nextflow ≥ 25.10 and Apptainer (each process runs in a pinned container; the
introgression pipeline also needs its custom image, see its README), and the input links in
[data/](data/README.md). Each analysis is a Nextflow pipeline with its settings in a params file:

```bash
cd species_tree  && nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml
cd introgression && nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml   # needs the mitogenomes, see its README
cd comparison    && nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml \
                      --compare_synteny false --outdir results/Porites_sp_v1_2-no-synt
cd hellberg_analysis/hellberg && nextflow run ../main.nf -params-file params_Porites_sp_v1_2.yaml
```

The pipeline folders share this layout (`hellberg_analysis` keeps its params file in `hellberg/` and its resources in `conf/`):

| Path | Content |
| --- | --- |
| `main.nf` | workflow and results layout (`output {}` block) |
| `modules/`, `bin/` | processes; their scripts |
| `params/*.yaml` | run settings (inputs, output folder) |
| `nextflow.config` | defaults, profiles, error handling, run reports |
| `process_resources.config` | cpus, memory and time per process |
| `plots/` | figure scripts (`plots/scripts/`); the commands are in each README |

`shared/scripts/setup.R` holds what all figure scripts share: names, colours and plot functions. The
multi-panel manuscript figures are glued from the panels of the analyses by one script, after the figure commands of each README:

```bash
Rscript shared/scripts/make_composites.R   # -> shared/plots/composite_1a ... composite_S1
```

Results and the contents of `data/` are not tracked.

### Figure environments

The headers of the figure scripts name the environment they run in:

| Name in the headers | Content |
| --- | --- |
| `r_env_DESeq2` | R 4.4.3: ggplot2 4.0.2, dplyr 1.2.0, tidyr 1.3.2, readr 2.1.6, stringr 1.6.0, forcats 1.0.1, patchwork 1.3.2, cowplot 1.2.0, ggrepel 0.9.6, gridExtra 2.3, gtable 0.3.6, scales 1.4.0, ape 5.8.1, ggtree 3.14.0, magick 2.9.0, png 0.1.8, jsonlite 2.0.0, ragg 1.4.0, svglite 2.2.2, systemfonts 1.3.1; `rsvg-convert` 2.60.2 (librsvg) |
| `phylo` | R 4.5.2: ape 5.8.1, phangorn 2.12.1 (NeighborNet layout only) |
| `VTK2026_Annotate` | Python 3.11.14: matplotlib 3.10.8, pyCirclize 1.10.1 (circular maps only) |

### Figure font

The manuscript figures use PP Mori by [Pangram Pangram](https://pangrampangram.com/products/mori). Its
[licence](https://pangrampangram.com/pages/eula) does not allow redistribution, so it is not in this repository. Get it
from the foundry and put the Regular, RegularItalic, SemiBold and SemiBoldItalic files (`.otf`) in
`shared/fonts/PP_Mori/`. Without it the scripts use [Arimo](https://fonts.google.com/specimen/Arimo) (free): same
content, slightly different text widths.

## Citation

If you use this code, please cite the software release: see [CITATION.cff](CITATION.cff), or **Cite this repository** on GitHub. The accompanying article:

> Colin L., Forcioli D., Manns H., Seifert A., Himawan M. R., Voolstra C. R. A high-quality reference genome for a previously unrecognised *Porites* lineage from the Indonesian Coral Triangle. Manuscript in preparation.

Changes between releases are in [CHANGELOG.md](CHANGELOG.md).

## License

[MIT](LICENSE)
