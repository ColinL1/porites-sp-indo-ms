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

Link the GenomeMaker results first: `ln -s <path>/GenomeMaker/results_v1.2 results_v1.2`

```bash
cd plots
mkdir -p data kmer_spectrum btk gene_support supplement annotation_qc mitogenome genome_circos
RES=../results_v1.2
REL=$RES/release_curation/Porites_sp_v1.2
ANN=$REL/annotation/Porites_sp._Indonesia_ID_GA_Por_15

# names, colours and font of shared/scripts/setup.R, for the Python scripts
Rscript scripts/style_json.R data/style.json

# snail plot of the release; blob plot before contamination filtering
bash scripts/btk_view.sh $RES/03f_final_snail/final_blobdir snail btk/snail 2400
bash scripts/blob_supplement.sh $RES/03_filtering/blobtools/btk supplement/blob

# gene-model support and OMArk
bash scripts/omark_release.sh $ANN.proteins.fa $ANN.gff3 <path>/omamer/Metazoa.h5 annotation_qc/omark_release 64
Rscript scripts/gene_support.R $ANN.gff3 annotation_qc/omark_release/omark_out/proteins.sum gene_support/gene_support

# circular maps of the mitogenome and the genome
python scripts/mito_circular_map.py data/style.json $REL/mitogenome/mitogenome.fasta \
  $REL/mitogenome/mitogenome.liftoff.gff3 mitogenome/mitogenome
python scripts/genome_circos.py data/style.json $REL/genome/Porites_sp._Indonesia_ID_GA_Por_15.scaffolds.fa \
  $ANN.gff3 $REL/repeats/repeats.gff3 14 genome_circos/genome_circos --window 500000 --unplaced \
  --links $REL/annotation/extra/possible_haplotigs.tsv

# GenomeScope2 (k 21, ploidy 2, initial coverage 6), in its container; KMER_HIST: k-mer histogram of all
# Porechop-trimmed reads, 01_kmer_genome_size/meryl/kmer_db.meryl.hist of a GenomeMaker run with
# --kmer_min_quality 0 (the default, 15, keeps only reads of mean quality >= 15)
Rscript scripts/genomescope_curves.R $KMER_HIST kmer_spectrum/genomescope_all_reads_v1.1_noheader 21 2 6 2000x2443
Rscript scripts/genomescope_curves.R $KMER_HIST kmer_spectrum/genomescope_all_reads_v1.1_wide 21 2 6 2750x2330
# the standalone k-mer figure (R environment)
Rscript scripts/genomescope_supplement.R kmer_spectrum/genomescope_all_reads_v1.1_wide/transformed_linear_plot.png \
  supplement/genomescope 5.5
```
