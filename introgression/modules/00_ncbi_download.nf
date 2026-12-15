// modules/00_ncbi_download.nf -- genome FASTA of one NCBI accession (references listed by accession in references.tsv).
// FASTA-only copy of ../../comparison/modules/ncbi_download.nf (which also needs the GFF3).
// Included by ../main.nf (as in ../../species_tree/modules/00_ncbi_download.nf).

process NCBI_DOWNLOAD {
    conda 'conda-forge::ncbi-datasets-cli=18.39.0'
    container 'docker.io/staphb/ncbi-datasets:18.39.0'
    tag "${name}"

    input:
    tuple val(name), val(accession)

    output:
    tuple val(name), path("${accession}.genomic.fna")

    script:
    """
    datasets download genome accession ${accession} --include genome --no-progressbar --filename ncbi_dataset.zip
    unzip -q -o ncbi_dataset.zip
    mv ncbi_dataset/data/${accession}/*_genomic.fna ${accession}.genomic.fna
    rm -rf ncbi_dataset ncbi_dataset.zip
    """

    stub:
    """
    printf '>s1\\nACGT\\n' > ${accession}.genomic.fna
    """
}
