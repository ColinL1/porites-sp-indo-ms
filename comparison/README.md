# Comparison

Assembly and annotation of *Porites* sp. Indonesia compared with the annotated NCBI *Porites* genomes and
*Acropora millepora*. Every genome, ours included, is re-annotated with the same functional annotation, so
the comparison is not biased by different annotation pipelines.

## Steps

```mermaid
flowchart LR
    A["New genome<br/>FASTA + GFF3"] --> C
    B["NCBI genomes<br/>by accession"] --> D["Download"] --> C["Gene models<br/>normalised, untranslatable dropped"]
    C --> E["Proteins"]
    E --> F["eggNOG-mapper"]
    E --> G["InterProScan"]
    E --> H["Phobius"]
    F & G & H --> I["funannotate annotate<br/>per genome"]
    I --> J["funannotate compare<br/>all genomes"]
```

## How to run

The manuscript uses the run without synteny:

```bash
cd comparison
# workstation
nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml \
    --compare_synteny false --outdir results/Porites_sp_v1_2-no-synt
# BinAC 2
nextflow run main.nf -profile binac2 -params-file params/Porites_sp_v1_2_binac2-nosynt.yaml
```

The params file lists the genomes (by path or NCBI accession), the databases and the output folder.
`compare_synteny: false` runs ProteinOrtho without synteny, as its own step. The other params files keep synteny
on (`compare_synteny: true`), which did not finish on the workstation with these fragmented assemblies.

## Results

```text
results/Porites_sp_v1_2-no-synt/
├── 00_inputs/                       params, downloaded NCBI genomes
├── 01_prepared/<genome>/            gene models
├── 02_proteins/<genome>/
├── 03_functional_annotation/<genome>/
│   └── eggnog/ interproscan/ phobius/ funannotate/
├── 04_compare/funannotate_compare/  report and comparison tables
└── pipeline_info/                   run reports
```

## Figures

One script per figure. The GO enrichment needs the Gene Ontology release funannotate used (2024-11-03).

```bash
cd comparison/plots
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

Multi-panel figures: `shared/scripts/make_composites.R`, after these (see the [root README](../README.md)).

## Genomes

| Genome | Source |
| --- | --- |
| *Porites* sp. Indonesia | release v1.2, `../data/results_v1.2/release_curation/` |
| *P. harrisoni* | GCA_040938025.2 |
| *P. lutea* | GCF_958299795.1 |
| *P. evermanni* | GCA_942486025.1 |
| *P. lobata* | GCA_942486035.1 (annotated; the introgression parent GCA_973946955.1 has no annotation) |
| *A. millepora* | GCF_013753865.1 |

## Tools and settings

| Step | Tool | Settings |
| --- | --- | --- |
| `00_inputs/ncbi` | ncbi-datasets-cli 18.39.0 | genomes given by accession |
| `01_prepared` | AGAT 1.7.0, `bin/ncbi_ref_prep.pl` | sequence names of at most 16 characters, no organelle sequences, gene models only |
| `01_prepared` | gffread 0.12.7 | mRNAs with an in-frame stop removed |
| `02_proteins` | gffread 0.12.7 | |
| `03_functional_annotation` | eggNOG-mapper 2.1.15 | `-m mmseqs` |
| `03_functional_annotation` | InterProScan 5.73-104.0, Phobius 1.01 | Phobius `-short` |
| `03_functional_annotation` | funannotate 1.8.17 `annotate` | `--busco_db metazoa`; gene IDs prefixed with the genome name |
| `04_compare` | ProteinOrtho (in the funannotate 1.8.17 image) | `-singles -selfblast`, no `-synteny` |
| `04_compare` | funannotate 1.8.17 `compare` | `--ml_method raxml --num_orthos 500`, no dN/dS, no outgroup |

Phobius needs a licence and is installed by the user (`phobius_dir`). The InterProScan data must match the version
above. On BinAC 2, put the new genome in `comparison/inputs/` and the databases in `comparison/db/` (see the header of
the params file); if the nodes cannot reach NCBI, download the genomes first and list them as `fasta` + `gff`.
