// modules/locate.nf -- Each locus found in the target: BLAST of its references, regions, copies, primers, genes.

process MAKEBLASTDB {
    container 'quay.io/biocontainers/blast:2.17.0--hb02a186_1'

    input:
    tuple path(target), path(fai)

    output:
    path 'db'

    script:
    """
    mkdir db
    makeblastdb -in ${target} -dbtype nucl -out db/target -parse_seqids
    """
}

process BLAST_LOCUS {
    tag "${locus}"
    container 'quay.io/biocontainers/blast:2.17.0--hb02a186_1'

    input:
    tuple val(locus), path(refs)
    path db

    output:
    tuple val(locus), path("${locus}.blast.tsv")

    script:
    """
    blastn -task blastn -query ${refs} -db ${db}/target -evalue ${params.blast_evalue} -max_target_seqs 50 \\
      -max_hsps 10 -num_threads ${task.cpus} \\
      -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen' \\
      > ${locus}.blast.tsv
    """
}

process LOCATE_LOCUS {
    tag "${locus}"
    container 'community.wave.seqera.io/library/python_pysam:c55cdf8461be52e7'

    input:
    tuple val(locus), path(blast)
    tuple path(target), path(fai)
    path gff
    path primers

    output:
    tuple val(locus), path("${locus}.bed"), emit: bed
    path "${locus}.locus.tsv", emit: table
    path "${locus}.regions.tsv", emit: regions

    script:
    def g = gff.name != 'NO_GFF' ? "--gff ${gff}" : ''
    """
    locate_locus.py --locus ${locus} --blast ${blast} --fasta ${target} ${g} --primers ${primers} \\
      --copy_cov ${params.copy_cov} --copy_frac ${params.copy_frac}
    """
}

process CALL_REGIONS {
    container 'community.wave.seqera.io/library/python_pysam:c55cdf8461be52e7'

    input:
    path beds
    tuple path(target), path(fai)

    output:
    path 'call_regions.bed'

    script:
    """
    # nuclear locus spans +/- ${params.call_flank} bp: the regions where the ONT reads are called and phased
    cat ${beds} | awk '\$1 != "mito"' > spans.bed
    python - <<'PY'
size = dict(l.split()[:2] for l in open('${fai}'))
with open('spans.bed') as fh, open('call_regions.bed', 'w') as out:
    for l in fh:
        c, s, e = l.split()[:3]
        out.write(f"{c}\\t{max(0, int(s) - ${params.call_flank})}\\t{min(int(size[c]), int(e) + ${params.call_flank})}\\n")
PY
    sort -k1,1 -k2,2n -o call_regions.bed call_regions.bed
    """
}
