# Introgression

Is *Porites* sp. Indonesia a hybrid of *P. lobata* and *P. harrisoni*, or does it carry introgression from either?

```mermaid
flowchart LR
    subgraph inputs [Inputs]
        direction TB
        genome["New genome<br/>and ONT reads"]
        refs["Reference genomes<br/>(references.tsv)"]
        mitos["Mitogenomes<br/>(mitogenomes/)"]
    end
    subgraph variants [Variants]
        direction TB
        het["SNV calling<br/>(01_heterozygosity)"]
        phase["Phasing<br/>(02_phasing)"]
        project["Reference alignment<br/>(03_reference_alignment)"]
    end
    subgraph tests [Tests]
        direction TB
        paint["Ancestry painting<br/>(04_ancestry_painting)"]
        dstat["D-statistics<br/>(05_d_statistics)"]
        twisst["Topology weights<br/>(06_twisst, 07_twisst_robustness)"]
        hyde["HyDe<br/>(08_hyde)"]
        pca["PCA, ADMIXTURE<br/>(09_pca_admixture)"]
        mito["Mitogenome tree<br/>(10_mitogenome)"]
    end
    subgraph result [Summary]
        summary["One row per test<br/>(summary/results.tsv)"]
    end
    inputs --> variants --> tests --> result
```

In brackets: the folder in `results/Porites_sp_v1_2_nf/`. Tools, settings and the columns of `references.tsv`:
[SETTINGS.md](SETTINGS.md).

## Run

1. Download the [reference mitogenomes](mitogenomes/README.md).
2. Build the container with Dsuite, HyDe and Twisst:

   ```bash
   apptainer build --fakeroot ~/SINGULARITY_CACHE/introgression_tools_1.0.sif containers/introgression_tools.def
   ```

3. Run the pipeline:

   ```bash
   nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml
   ```

## Figures

Run the pipeline first. Then create the [environment](../shared/environment.yml) (once) and activate it:

```bash
conda env create -f ../shared/environment.yml
conda activate porites-sp-indo-ms
```

Each command below makes one figure. Run them from this folder.

### Ancestry along the genome (Figure 3A)

```bash
Rscript plots/scripts/ancestry_painting.R
```

Result: `plots/ancestry_painting/ancestry_painting.png` and `.pdf`

### Topology weights (Figure 3B, C)

```bash
Rscript plots/scripts/twisst.R
```

Result: `plots/twisst/twisst.png` and `.pdf`

### Mitogenome tree (Figure S3)

```bash
Rscript plots/scripts/mitogenome.R
```

Result: `plots/mitogenome/mitogenome.png` and `.pdf`

### PCA and ADMIXTURE

Extra analysis, not shown in the manuscript figures.

```bash
Rscript plots/scripts/pca_admixture.R
```

Result: `plots/pca_admixture/pca_admixture.png` and `.pdf`
