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

Run the pipeline first. Then create the [environment](../shared/environment.yml) (once) and activate it:

```bash
conda env create -f ../shared/environment.yml
conda activate porites-sp-indo-ms
```

Each command below makes one figure. Run them from this folder.

### Both trees face to face

The ASTRAL species tree against the concatenated tree.

```bash
Rscript plots/scripts/tanglegram.R
```

Result: `plots/tanglegram/tanglegram_large.png` and `.pdf`

### Species tree with quartet support

```bash
Rscript plots/scripts/astral_quartets.R
```

Result: `plots/astral_quartets/astral_quartets_large.png` and `.pdf`

### Concatenated tree

```bash
Rscript plots/scripts/concat_phylogram.R
```

Result: `plots/concat_phylogram/concat_phylogram_large.png` and `.pdf`

The figures show the `large` taxon set. Add `small` to a command for the other one, for example
`Rscript plots/scripts/tanglegram.R small`.
