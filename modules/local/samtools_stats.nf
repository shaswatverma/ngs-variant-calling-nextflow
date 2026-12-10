process SAMTOOLS_STATS {
    tag "${meta.id}"
    label 'core'
    label 'process_low'
    publishDir "${params.outdir}/qc/samtools", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path intervals

    output:
    tuple val(meta), path("${meta.id}.stats")       , emit: stats
    tuple val(meta), path("${meta.id}.flagstat")    , emit: flagstat
    tuple val(meta), path("${meta.id}.depth.tsv.gz"), emit: depth

    script:
    def region = intervals ? "-b ${intervals}" : ''
    """
    samtools stats --reference ${fasta} ${bam} > ${meta.id}.stats
    samtools flagstat ${bam} > ${meta.id}.flagstat
    # per-base depth (MAPQ>=20, incl. zero-coverage bases) over the target region
    samtools depth -a -Q 20 ${region} ${bam} | gzip -c > ${meta.id}.depth.tsv.gz
    """
}
