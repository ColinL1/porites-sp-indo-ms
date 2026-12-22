# Reference mitogenomes (NCBI nuccore, downloaded 2026-11-02)

Used through the `mito` column of `../references.tsv`. Where the reference assembly has its
own mitogenome (same BioSample), that one is used; otherwise the species' RefSeq record.

| Accession | Species | Length | Source | Used for |
|---|---|---|---|---|
| OZ316978.1 | *P. lobata* | 18,647 | organelle of GCA_973946955.1 (BioSample SAMEA115388854) | Plobata1; Plobata3 (GCA_973404555.1 is the alternate haplotype of the same colony) |
| NC_030186.1 | *P. lobata* | 18,647 | RefSeq, a different individual (GCA_942486035.1 has no mitogenome) | Plobata2 |
| CM137701.1 | *P. harrisoni* | 18,639 | organelle of GCA_040938025.2 (isolate UAE_SA_Phar_03); also the bait | Pharrisoni |
| OZ037789.1 | *P. cylindrica* | 18,647 | organelle of GCA_964035525.1 (SAMEA110640074) | Pcylindrica1; Pcylindrica2 (alternate haplotype of the same colony) |
| OZ038022.1 | *P. divaricata* | 18,652 | organelle of GCA_964035745.1 (SAMEA12815083) | Pdivaricata2 |
| LC605627.1 | *P. australiensis* | 18,647 | isolate "Sesoko_Pausgenome", the genome project of GCA_022179025.1 (whose assembly has no mitogenome) | Paustraliensis |
| OY283138.1 | *P. lutea* | 18,642 | organelle of GCA_958299795.1, the GenBank twin of GCF_958299795.1 (same BioSample SAMEA110183911) | Plutea2 |
| OZ038006.1 | *P. rus* | 18,643 | organelle of GCA_964035705.1, extracted from the assembly (2026-12-14) | Prus3 |

The FASTA files are not tracked. Download them into this folder, one file per accession (`<accession>.fasta`,
the names `references.tsv` and `mito_bait` in `../nextflow.config` expect):

```bash
cd introgression/mitogenomes
for a in OZ316978.1 NC_030186.1 CM137701.1 OZ037789.1 OZ038022.1 LC605627.1 OY283138.1 OZ038006.1; do
  curl -sSf -o "$a.fasta" "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$a&rettype=fasta&retmode=text"
  sleep 1
done
```

*P. evermanni* has no entry here: its mitogenome is taken from the assembly by the pipeline.
