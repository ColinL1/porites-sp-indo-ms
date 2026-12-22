# hellberg_analysis: Hellberg et al. 2016 markers with Porites sp. (ID_GA_Por_15) added

`main.nf` (one Apptainer container per process): the analysis of
Hellberg et al. 2016 (J. Biogeogr. 43:2147) with the target added. Their five single-copy nuclear markers
(ATPsb, An1, MM32, MM100, MM271), their GenBank sequences only; does the target sit apart from the named
species' clusters? Inputs: assembly, mitogenome, GFF, ONT reads, GenBank.

## Run

```bash
cd hellberg && nextflow run ../main.nf -params-file params_Porites_sp_v1_2.yaml
# BinAC 2: add -profile binac2
```

## Figure

NeighborNet of the POFAD distances, all five loci: the layout (phangorn), then the plot.

```bash
cd hellberg_analysis/plots
mkdir -p pofad_network
POFAD=../hellberg/results/Porites_sp_v1_2/06_pofad/all_loci/all_loci
Rscript scripts/network_layout.R $POFAD/pofad_standardized.tsv pofad_network/pofad_network_all
Rscript scripts/pofad_network.R  pofad_network/pofad_network_all $POFAD/pofad_individuals.tsv pofad_network/pofad_network_all
```

Multi-panel figures: `shared/scripts/make_composites.R`, after these (see the [root README](../README.md)).

## Layout

- `main.nf`: the workflow; its `output {}` block gives the result folders.
- `subworkflows/`, `modules/`: process groups and processes. `modules/ont.nf` and `bin/map_reads.sh` come from `../introgression`.
- `bin/`: Python, R and shell scripts the processes call.
- `assets/`: locus list, primers, GenBank queries and parsing rules (`*_hellberg.tsv`, `genbank_rules.tsv`).
- `hellberg/`: launch folder: the params file (data and paths, relative to that folder), and the run's `.nextflow/`, `work/` and `results/`. `nextflow.config`: analysis settings. `conf/`: cpus, memory, time.
- `plots/`: the manuscript's network figure.

## Results

```text
hellberg/results/Porites_sp_v1_2/
├── 00_inputs/                    params of the run
├── 01_references/                GenBank sequences per locus, table of species, individual and allele
├── 02_loci/                      position, copies and primer sites of each locus in the assembly
├── 03_target_alleles/            the two phased alleles of the new genome
├── 04_alignments/
├── 05_gene_trees/                trees with bootstrap support, placement of the new genome
├── 06_pofad/all_loci/            distances between individuals (pofad_target.tsv: new genome vs each species)
├── 06_pofad/without_MM271/       the same without MM271
├── 07_plots/                     gene trees, NeighborNets
└── pipeline_info/                run reports
```

## Tools and settings

| Step | Tool | Settings |
| --- | --- | --- |
| `02_loci` | BLAST+ 2.17.0 `blastn` | E-value <= 1e-10; a copy: at least half of the references aligned over >= 80% of their length |
| `03_target_alleles` | minimap2 2.31, Clair3 2.0.3, bcftools 1.24, WhatsHap 2.8 | loci +/- 5 kb; biallelic PASS SNVs, QUAL >= 10; no indels |
| `04_alignments` | PRANK 170427 | `-DNA +F -once` |
| `05_gene_trees` | RAxML-NG 1.2.2 | GTR+G, 1,000 bootstraps, seed 12345 |
| `06_pofad` | `bin/pofad.py` | simple indel coding; individuals typed at >= 3 loci |
| `07_plots` | R 4.5.2: ape 5.8-1, phangorn 2.12.1 | NeighborNet |

## Differences from Hellberg et al. 2016

- No *P. hawaiiensis* (not in GenBank): trees are rooted on *P. lichen* and *P. randalli*, or at the midpoint when these
  are not monophyletic.
- No MrBayes trees and no IMa2 (IMa2 needs a population sample; the new genome is one individual).
- PRANK instead of its GUI PRANKSTER, indel coding without SeqState, NeighborNet in phangorn instead of SplitsTree
  (`pofad_standardized.nex` opens in SplitsTree).

## Notes

- MM271 has 5 copies in the assembly. The copy that matches the references best is used, and the POFAD distances are
  also computed without this locus.
- GenBank labels of one individual that differ between loci are merged when unambiguous (`1036` = `Gal1036`).
- Resources in `conf/` are mostly estimates, not tuned to measured values.
