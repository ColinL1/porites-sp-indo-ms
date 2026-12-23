# Genome assembly and annotation

The genome was assembled and annotated with [GenomeMaker](https://github.com/ColinL1/GenomeMaker). This folder holds the
settings of that run ([porites_binac2.config](porites_binac2.config)) and the figure scripts.

```mermaid
flowchart LR
    subgraph inputs [Inputs]
        direction TB
        ont["Nanopore reads"]
        rna["RNA-seq reads"]
    end
    subgraph pipeline [GenomeMaker]
        direction TB
        assembly["Assembly"]
        annotation["Annotation"]
        release["Release curation"]
    end
    subgraph figures [Figures]
        direction TB
        asm["K-mer spectrum, snail plot, blob plot"]
        genes["Gene support, OMArk"]
        maps["Circular maps"]
    end
    inputs --> pipeline --> figures
```

## Figures

Link the GenomeMaker results and databases in [data/](../data/README.md). Then create the
[environment](../shared/environment.yml) (once) and activate it:

```bash
conda env create -f ../shared/environment.yml
conda activate porites-sp-indo-ms
```

Each command below makes one figure. Run them from this folder.

### Snail plot (Figure 1B)

```bash
bash plots/scripts/snail_plot.sh
```

Result: `plots/btk/snail.png` and `.pdf`

### K-mer spectrum (Figure S1)

Needs the k-mer histogram of all Porechop-trimmed reads: `01_kmer_genome_size/meryl/kmer_db.meryl.hist` of a
GenomeMaker run with `--kmer_min_quality 0`.

```bash
bash plots/scripts/kmer_spectrum.sh <path>/kmer_db.meryl.hist
```

Result: `plots/supplement/genomescope.png` and `.pdf`

### Mitogenome map (Figure S2)

```bash
python plots/scripts/mito_circular_map.py
```

Result: `plots/mitogenome/mitogenome.png` and `.pdf`

### Genome map

```bash
python plots/scripts/genome_circos.py
```

Result: `plots/genome_circos/genome_circos.png` and `.pdf`

### Blob plot before contamination filtering

```bash
bash plots/scripts/blob_supplement.sh
```

Result: `plots/supplement/blob.png` and `.pdf`

### Gene support

The first run also runs OMArk on the proteins (32 threads).

```bash
Rscript plots/scripts/gene_support.R
```

Result: `plots/gene_support/gene_support.png` and `.pdf`
