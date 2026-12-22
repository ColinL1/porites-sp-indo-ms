# Comparison: tools and settings

| Step | Tool | Settings |
| --- | --- | --- |
| `00_inputs/ncbi` | ncbi-datasets-cli 18.39.0 | genomes given by accession |
| `01_prepared` | AGAT 1.7.0, `bin/ncbi_ref_prep.pl` | sequence names of at most 16 characters, no organelle sequences, gene models only |
| `01_prepared` | gffread 0.12.7 | mRNAs with an in-frame stop removed |
| `02_proteins` | gffread 0.12.7 | |
| `03_functional_annotation` | eggNOG-mapper 2.1.15 | `-m mmseqs` |
| `03_functional_annotation` | InterProScan 5.73-104.0, Phobius 1.01 | Phobius `-short` |
| `03_functional_annotation` | funannotate 1.8.17 `annotate` | `--busco_db metazoa --force`; gene IDs prefixed with the genome name |
| `04_compare` | ProteinOrtho (in the funannotate 1.8.17 image) | `-singles -selfblast`, no `-synteny` |
| `04_compare` | funannotate 1.8.17 `compare` | `--ml_method raxml --num_orthos 500`, no dN/dS, no outgroup |

On the BinAC 2 cluster, use `-profile binac2` and `params/Porites_sp_v1_2_binac2-nosynt.yaml`.
