# Hellberg et al. 2016 markers

Where *Porites* sp. Indonesia falls among the species of Hellberg et al. 2016 (J. Biogeogr. 43:2147), from their five
nuclear markers: ATPsb, An1, MM32, MM100 and MM271.

```mermaid
flowchart LR
    subgraph inputs [Inputs]
        direction TB
        genome["New genome<br/>and ONT reads"]
        genbank["GenBank sequences"]
    end
    subgraph markers [Markers]
        direction TB
        refs["Reference sequences<br/>(01_references)"]
        loci["Loci in the new genome<br/>(02_loci)"]
        alleles["Phased alleles<br/>(03_target_alleles)"]
    end
    subgraph analysis [Analysis]
        direction TB
        align["Alignments<br/>(04_alignments)"]
        trees["Gene trees<br/>(05_gene_trees)"]
        pofad["Distances between individuals<br/>(06_pofad)"]
    end
    subgraph plots [Plots]
        nets["Gene trees, NeighborNets<br/>(07_plots)"]
    end
    inputs --> markers --> analysis --> plots
```

In brackets: the folder in `hellberg/results/Porites_sp_v1_2/`. Tools, settings and differences from the paper:
[SETTINGS.md](SETTINGS.md).

## Run

```bash
cd hellberg
nextflow run ../main.nf -params-file params_Porites_sp_v1_2.yaml
```

## Figure

Run the pipeline first. Then create the [environment](../shared/environment.yml) (once) and activate it:

```bash
conda env create -f ../shared/environment.yml
conda activate porites-sp-indo-ms
```

Run the command from this folder.

### Network of the individuals (Figure 2A)

Distances between the new genome and the individuals of Hellberg et al. 2016.

```bash
Rscript plots/scripts/pofad_network.R
```

Result: `plots/pofad_network/pofad_network_all.png` and `.pdf`
