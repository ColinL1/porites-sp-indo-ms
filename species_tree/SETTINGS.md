# Species tree: tools and settings

| Step | Tool | Settings |
| --- | --- | --- |
| download | ncbi-datasets-cli 18.39.0 | genome FASTA of each accession |
| `01_busco` | BUSCO 6.1.0 | genome mode, anthozoa_odb12, offline |
| `02_loci` | `bin/shared_loci.py` | loci complete and single-copy in every genome of the set; protein sequences |
| `03_alignments` | MAFFT 7.526, trimAl 1.5.1 | `--auto`; `-automated1` |
| `04_concat` | AMAS 1.0, IQ-TREE 3.1.3 | one partition per locus; `-m MFP -bb 1000 -alrt 1000` |
| `05_gene_trees` | IQ-TREE 3.1.3 | one tree per locus (`-S`), `-m MFP` |
| `06_astral` | ASTRAL-IV (ASTER 1.25) | `-u 2 --root <outgroup>`, unconstrained |
| `07_plots` | R 4.5.2: ape 5.8-1, phytools 2.5-2, phangorn 2.12.1 | quartet support, tanglegram, normalised RF |
