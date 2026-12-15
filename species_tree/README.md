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

Manuscript figures: `plots/run_all.sh` (composites: `shared/scripts/make_composites.R`). Tool versions and settings of each step: [docs/pipeline.md](docs/pipeline.md).
