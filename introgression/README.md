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

```bash
cd plots
mkdir -p ancestry_painting twisst pca_admixture mitogenome
RES=../results/Porites_sp_v1_2_nf
Rscript scripts/ancestry_painting.R $RES ancestry_painting/ancestry_painting   # ancestry along the genome
Rscript scripts/twisst.R            $RES twisst/twisst                         # topology weights
Rscript scripts/pca_admixture.R     $RES pca_admixture/pca_admixture           # PCA and ADMIXTURE
Rscript scripts/mitogenome.R        $RES mitogenome/mitogenome                 # mitogenome tree
```
