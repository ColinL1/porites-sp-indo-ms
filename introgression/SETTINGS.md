# Introgression: tools and settings

| Step | Tool | Settings |
| --- | --- | --- |
| download | ncbi-datasets-cli 18.39.0 | genome FASTA of each accession |
| `01_heterozygosity` | minimap2 2.31, Clair3 2.0.3, bcftools 1.24, mosdepth 0.3.14 | scaffolds of at least 10 Mb; `-ax map-ont`; model `r1041_e82_400bps_sup_v520`, `--min_coverage=4`; biallelic PASS SNVs, QUAL >= 10; depth in 5 kb bins |
| `02_phasing` | WhatsHap 2.8 | `phase` per scaffold, `stats`, `haplotag` |
| `03_reference_alignment` | minimap2 2.31, `paftools.js` | `-cx asm10` or `asm20`; `call -L 10000 -l 5000` |
| `04_ancestry_painting` | `diagnostic_sites.py`, `ancestry_painting.py` | per haplotype >= 3 reads, >= 75% agreement, base quality >= 7; blocks of >= 10 sites; 100 kb windows |
| `05_d_statistics` | Dsuite 0.5 r58 `Dtrios` | one run per outgroup; reference calls of the new genome at GQ >= 8 |
| `06_twisst` | genomics_general (3924344), Twisst (a5e1003) | 50-SNP windows, NJ; new genome as two random pseudo-haplotypes (seed 1); `--method complete` |
| `07_twisst_robustness` | FastTree 2.2.0, Twisst (a5e1003) | outgroup *P. lutea*; windows of 50, 100, 200 and 500 SNPs x NJ or ML x three representations of the new genome |
| `08_hyde` | HyDe (phyde 1.0.2) | one run per non-parent species as outgroup; sites thinned to every n-th, n = sites // 200,000 |
| `09_pca_admixture` | plink2 2.0.0a.6.9, ADMIXTURE 1.3.0 | biallelic SNPs, at most 10% missing, MAF >= 0.05; K = 2 to 5, `--cv` |
| `10_mitogenome` | MAFFT 7.525, IQ-TREE 3.1.3 | `--auto --adjustdirection`; `-m MFP -B 1000 -seed 1`; rooted on *P. divaricata* |

Without `mito` in the params file, the mitogenome of the new genome is assembled from the reads (Flye 2.9.6).

## Reference panel

Columns of `references.tsv`:

| Column | Content |
| --- | --- |
| `name` | sample name (letters, digits, `_`) |
| `accession` or `fasta` | NCBI accession (downloaded) or path, not both |
| `preset` | minimap2 preset of the projection (`asm20` for divergent genomes) |
| `role` | exactly one `parent1` and one `parent2`; `outgroup` (D-statistics and Twisst run once per outgroup); `extra` (only in HyDe, PCA/ADMIXTURE and the mitogenome tree) |
| `species` | groups samples in HyDe and the PCA |
| `mito` | mitogenome FASTA; empty = extracted from the assembly |

Paths are relative to the folder of `references.tsv`.
