# Introgression

Tests whether *Porites* sp. Indonesia is a hybrid of *P. lobata* and *P. harrisoni*, or carries
introgression from either, with six other *Porites* species as outgroups: *P. lutea*, *P. evermanni*,
*P. rus*, *P. divaricata*, *P. cylindrica* and *P. australiensis*.

## Steps

```mermaid
flowchart LR
    A["New assembly<br/>+ ONT reads"] --> B["Map reads, call SNVs<br/>minimap2, Clair3"]
    B --> C["01 Heterozygosity"]
    B --> D["02 Phasing<br/>WhatsHap"]
    R["Reference genomes"] --> E["03 Project references<br/>onto the new assembly"]
    D --> F["04 Ancestry painting"]
    E --> F
    E --> J["Joint VCFs"]
    B --> J
    J --> G["05 D-statistics<br/>Dsuite"]
    J --> H["06 Twisst<br/>topology weights"]
    H --> I["07 Twisst robustness"]
    J --> K["08 HyDe"]
    J --> L["09 PCA, ADMIXTURE"]
    M["Mitogenomes<br/>new genome + references"] --> N["10 Mitogenome tree"]
    C & F & G & I & K & L & N --> S["Summary<br/>one row per test"]
```

## How to run

Download the reference mitogenomes first: [mitogenomes/README.md](mitogenomes/README.md).

```bash
cd introgression
nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml
```

The params file sets the new genome (`name`, `fasta`, `mito`, `agp`), the reads and the output folder;
the reference panel (parents, outgroups, extra genomes) is in `references.tsv`: an NCBI accession
(downloaded) or a FASTA path per genome, and a mitogenome path relative to it. Most tools run in pinned
BioContainers images; Dsuite, HyDe and Twisst need the custom image, built once:

```bash
cd containers && apptainer build --fakeroot ~/SINGULARITY_CACHE/introgression_tools_1.0.sif introgression_tools.def
```

## Results

```text
results/Porites_sp_v1_2_nf/
├── 00_inputs/                scaffold set, panel and params of the run
├── 01_heterozygosity/        het SNVs, read depth
├── 02_phasing/               phase blocks, phased VCF
├── 03_reference_alignment/   each reference projected onto the new assembly
├── 04_ancestry_painting/     painting of the two haplotypes
├── 05_d_statistics/<og>/     D, f4-ratio per outgroup
├── 06_twisst/                topology weights per outgroup
├── 07_twisst_robustness/     weights over the grid of settings
├── 08_hyde/                  HyDe tests
├── 09_pca_admixture/         PCA and ADMIXTURE
├── 10_mitogenome/            mitogenome tree
├── summary/results.tsv       one row per test
└── pipeline_info/            run reports
```

## Figures

One script per figure. Each takes the results folder and an output prefix.

```bash
cd introgression/plots
mkdir -p ancestry_painting twisst pca_admixture mitogenome
RES=../results/Porites_sp_v1_2_nf
Rscript scripts/ancestry_painting.R $RES ancestry_painting/ancestry_painting   # ancestry along the genome
Rscript scripts/twisst.R            $RES twisst/twisst                         # topology weights
Rscript scripts/pca_admixture.R     $RES pca_admixture/pca_admixture           # PCA and ADMIXTURE
Rscript scripts/mitogenome.R        $RES mitogenome/mitogenome                 # mitogenome tree
```

Multi-panel figures: `shared/scripts/make_composites.R`, after these (see the [root README](../README.md)).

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

## Tools and settings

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
