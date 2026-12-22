# Species tree

Placement of *Porites* sp. Indonesia among *Porites* from single-copy BUSCO proteins: concatenated
maximum likelihood (IQ-TREE) and coalescent (ASTRAL-IV) trees, each for two taxon sets (`small`: one
genome per species, `large`: all genomes), rooted on *Acropora muricata*.

## Steps

```mermaid
flowchart LR
    T["genomes.tsv"] --> A["NCBI download<br/>by accession"]
    T --> F["FASTA files"]
    A --> B["BUSCO<br/>every genome, anthozoa_odb12"]
    F --> B
    B --> C["Shared single-copy loci<br/>per taxon set"]
    C --> D["Align and trim<br/>MAFFT, trimAl"]
    D --> E["Concatenated ML tree<br/>IQ-TREE"]
    D --> G1["Gene trees<br/>IQ-TREE, one per locus"]
    G1 --> G["Species tree<br/>ASTRAL-IV"]
    E --> H["Plots<br/>quartet support, tanglegram"]
    G --> H
```

## How to run

```bash
cd species_tree
nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml
```

`genomes.tsv` lists every genome, the new one and the references: its name (the tip label), an NCBI
accession (downloaded) or a FASTA path, and the taxon sets it belongs to. The params file points to it and
sets the outgroup the trees are rooted on (`outgroup`, a name in `genomes.tsv` that is in both sets; no default)
and the output folder. Tools run in pinned containers (Apptainer); `-resume` reuses finished tasks.

## Results

```text
results/Porites_sp_v1_2/
├── 00_inputs/          params and genomes.tsv of the run
├── 01_busco/           BUSCO run of every genome
├── 02_loci/<set>/      loci shared by all genomes of the set
├── 03_alignments/<set>/
├── 04_concat/<set>/    concatenated ML tree (<set>_concat.treefile)
├── 05_gene_trees/<set>/
├── 06_astral/<set>/    ASTRAL-IV species tree (<set>_astral.tre)
├── 07_plots/<set>/     analysis plots
└── pipeline_info/      run reports
```

## Figures

One script per figure, for the `large` taxon set (for `small`, replace `large` everywhere). Each writes PDF, PNG,
a TSV of the plotted values and an `.rds` panel.

```bash
cd species_tree/plots
mkdir -p astral_quartets tanglegram concat_phylogram
OG=Amuricata_GCA_036669905.1
ASTRAL=../results/Porites_sp_v1_2/06_astral/large/large_astral.tre
CONCAT=../results/Porites_sp_v1_2/04_concat/large/large_concat.treefile
Rscript scripts/astral_quartets.R  $ASTRAL $OG         astral_quartets/astral_quartets_large     # quartet support
Rscript scripts/tanglegram.R       $ASTRAL $CONCAT $OG tanglegram/tanglegram_large               # ASTRAL-IV vs concatenated tree
Rscript scripts/concat_phylogram.R $CONCAT $OG         concat_phylogram/concat_phylogram_large   # concatenated ML tree
```

Multi-panel figures: `shared/scripts/make_composites.R`, after these (see the [root README](../README.md)).

## Tools and settings

| Step | Tool | Settings |
| --- | --- | --- |
| download | ncbi-datasets-cli 18.39.0 | genome FASTA of each accession |
| `01_busco` | BUSCO 6.1.0 | genome mode, anthozoa_odb12, offline |
| `02_loci` | `bin/shared_loci.py` | loci complete and single-copy in every genome of the set; protein sequences |
| `03_alignments` | MAFFT 7.526, trimAl 1.5.1 | `--auto`; `-automated1` |
| `04_concat` | AMAS 1.0, IQ-TREE 3.1.3 | one partition per locus; `-m MFP -bb 1000 -alrt 1000` |
| `05_gene_trees` | IQ-TREE 3.1.3 | one tree per locus (`-S`), `-m MFP` |
| `06_astral` | ASTRAL-IV (ASTER 1.25) | `-u 2 --root <outgroup>`, unconstrained |
| `07_plots` | R 4.5.2: ape 5.8-1, phytools 2.5-2, phangorn 2.12.1 | quartet support, tanglegram, normalised RF |

The BUSCO lineage dataset must be in `../data/busco_downloads` (`busco_download_path`).
