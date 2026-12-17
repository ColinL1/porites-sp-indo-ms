# hellberg_analysis: Hellberg et al. 2016 markers with Porites sp. (ID_GA_Por_15) added

`main.nf` (Nextflow strict syntax, 26.04; one Apptainer container per process): the analysis of
Hellberg et al. 2016 (J. Biogeogr. 43:2147) with the target added. Their five single-copy nuclear markers
(ATPsb, An1, MM32, MM100, MM271), their GenBank sequences only; does the target sit apart from the named
species' clusters? Inputs: assembly, mitogenome, GFF, ONT reads, GenBank.

The earlier five-marker test with BPP delimitation (`main_markers.nf`) is in `archive/` (not tracked), the ezRAD
placement (`main_ezrad.nf`) in `../other/`. Each is self-contained.

## Run

```bash
cd hellberg && nextflow run ../main.nf -params-file params_Porites_sp_v1_2.yaml
# BinAC 2: add -profile binac2
```

Manuscript figure (NeighborNet, composite_1b and 3d/3e): `plots/run_all.sh`, then `shared/scripts/make_composites.R`.

## Layout

- `main.nf`: the workflow; its `output {}` block gives the result folders.
- `subworkflows/`, `modules/`: process groups and processes. `modules/ont.nf` and `bin/map_reads.sh` come from `../introgression`.
- `bin/`: Python, R and shell scripts the processes call.
- `assets/`: locus list, primers, GenBank queries and parsing rules (`*_hellberg.tsv`, `genbank_rules.tsv`).
- `hellberg/`: launch folder: the params file (data and paths, relative to that folder), and the run's `.nextflow/`, `work/` and `results/`. `nextflow.config`: analysis settings. `conf/`: cpus, memory, time.
- `plots/`: the manuscript's network figure. `notes/`: methods text, the MM271 copies.

## Results

`main.nf` -> `hellberg/results/Porites_sp_v1_2/`: `00`-`03` as `main_markers.nf` (MM271 primers MM271f2 / MM271R checked), `04_alignments` (PRANK), `05_gene_trees` (RAxML-NG, GTR+G, 1,000 bootstraps; placement of the target), `06_pofad/all_loci` and `06_pofad/without_MM271` (POFAD distances between individuals: `pofad_target.tsv` target vs each species, `pofad_separation.tsv` nearest-neighbour distances, `pofad_standardized.nex` for SplitsTree), `07_plots` (gene trees; NeighborNets of all individuals and without the outgroup species in `all_loci/` and `without_MM271/`). Differences from the paper: no *P. hawaiiensis* (not in GenBank; trees are rooted on *P. lichen* + *P. randalli*, midpoint when those are not monophyletic), no MrBayes, no IMa2 (needs a population sample of the new lineage), PRANK instead of PRANKSTER, simple indel coding without SeqState, NeighborNet in phangorn instead of SplitsTree. GenBank labels of one individual that differ between loci are merged when unambiguous (`1036` = `Gal1036`); 4 labels typed at a single locus are left out of POFAD.

## Notes

- MM271 has 5 copies in the assembly; the copy all references match best is used (`notes/MM271_assembly.md`).
- Resources are estimates; replace them with trace values after the next run.
