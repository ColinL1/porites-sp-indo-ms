# Species tree

Where *Porites* sp. Indonesia sits within *Porites*, from single-copy BUSCO proteins. Every tree is built for two
taxon sets: `small` (one genome per species) and `large` (all genomes).

```mermaid
flowchart LR
    subgraph inputs [Inputs]
        genomes["Genomes<br/>(genomes.tsv)"]
    end
    subgraph loci [Loci]
        direction TB
        busco["BUSCO<br/>(01_busco)"]
        shared["Shared single-copy loci<br/>(02_loci)"]
        align["Alignment and trimming<br/>(03_alignments)"]
    end
    subgraph trees [Trees]
        direction TB
        concat["Concatenated ML tree<br/>(04_concat)"]
        gene["Gene trees<br/>(05_gene_trees)"]
        astral["ASTRAL species tree<br/>(06_astral)"]
    end
    subgraph plots [Plots]
        compare["Quartet support, tanglegram<br/>(07_plots)"]
    end
    inputs --> loci --> trees --> plots
```

In brackets: the folder in `results/Porites_sp_v1_2/`. Tools and settings: [SETTINGS.md](SETTINGS.md).

## Run

```bash
nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml
```

The genomes are listed in `genomes.tsv`, by NCBI accession or FASTA path.

## Figures

```bash
cd plots && mkdir -p astral_quartets tanglegram concat_phylogram
OUTGROUP=Amuricata_GCA_036669905.1
ASTRAL=../results/Porites_sp_v1_2/06_astral/large/large_astral.tre
CONCAT=../results/Porites_sp_v1_2/04_concat/large/large_concat.treefile

Rscript scripts/astral_quartets.R  $ASTRAL $OUTGROUP         astral_quartets/astral_quartets_large
Rscript scripts/concat_phylogram.R $CONCAT $OUTGROUP         concat_phylogram/concat_phylogram_large
Rscript scripts/tanglegram.R       $ASTRAL $CONCAT $OUTGROUP tanglegram/tanglegram_large
```
