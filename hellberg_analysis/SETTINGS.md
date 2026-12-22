# Hellberg et al. 2016 markers: tools and settings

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
