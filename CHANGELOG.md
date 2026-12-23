# Changelog

## v1.0.0

Code used for the analyses in the *Porites* sp. Indonesia genome manuscript (assembly release v1.2; BioProject PRJNA1548328, BioSample SAMN49911241).

### Added

- [genome-assembly-annotation](genome-assembly-annotation/README.md): run settings and figure code for the GenomeMaker assembly and annotation.
- [comparison](comparison/README.md): assembly and annotation quality against published *Porites* genomes (*Acropora millepora* as outgroup), re-annotated with the same workflow and compared with `funannotate compare`.
- [species_tree](species_tree/README.md): single-copy BUSCO orthologs, concatenated maximum likelihood (IQ-TREE) and multispecies coalescent (ASTRAL-IV), rooted on *Acropora muricata*.
- [introgression](introgression/README.md): phased variants, ancestry painting, D-statistics, topology weighting (Twisst), HyDe, PCA/ADMIXTURE and mitogenome phylogeny.
- [hellberg_analysis](hellberg_analysis/README.md): analysis based on Hellberg et al. 2016.
- [shared](shared/README.md): code of the multi-panel figures, the tables and the supplementary data.
- [supplementary](supplementary/README.md): supplementary figures, tables and data of the manuscript.
- Nextflow pipelines run each process in a pinned container (Apptainer).

### Known limitations

- Input data, results and the genome files are not in the repository; see [data/README.md](data/README.md).
