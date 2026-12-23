# Data

Inputs kept outside git. Place or link them here:

| Name | Content | Used by |
| --- | --- | --- |
| `results_v1.2` | GenomeMaker results of the assembly | all |
| `ont_reads.fastq.gz` | Nanopore reads (SRA SRR41887536), trimmed with Porechop | introgression, hellberg_analysis |
| `busco_downloads/` | BUSCO lineage `anthozoa_odb12` | species_tree |
| `GenomeMaker` | clone of [GenomeMaker](https://github.com/ColinL1/GenomeMaker) with its databases in `config/`, and `conf/` and `inputs/` of the run | genome-assembly-annotation, comparison, shared |
| `interproscan_data/` | data of InterProScan 5.73-104.0 | comparison |

The pipelines download the reference genomes from NCBI.
