/*
 * Base Quality Score Recalibration: model systematic sequencer errors from
 * mismatches at positions NOT in known-variant databases, then rewrite quals.
 */
process GATK_BQSR {
    tag "${meta.id}"
    label 'core'
    label 'process_medium'
    publishDir "${params.outdir}/alignment", mode: params.publish_dir_mode, pattern: "*.{bam,bai}"
    publishDir "${params.outdir}/qc/bqsr", mode: params.publish_dir_mode, pattern: "*.table"

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai
    path dict
    path known_sites
    path known_sites_tbi
    path intervals

    output:
    tuple val(meta), path("${meta.id}.recal.bam"), path("${meta.id}.recal.bam.bai"), emit: bam_bai
    tuple val(meta), path("${meta.id}.recal.table")                               , emit: table

    script:
    def known = known_sites.collect { "--known-sites ${it}" }.join(' ')
    def L     = intervals ? "-L ${intervals}" : ''
    def mem   = (task.memory.toGiga() * 0.8) as int
    """
    gatk --java-options "-Xmx${mem}g" BaseRecalibrator \\
        -I ${bam} -R ${fasta} ${known} ${L} \\
        -O ${meta.id}.recal.table

    gatk --java-options "-Xmx${mem}g" ApplyBQSR \\
        -I ${bam} -R ${fasta} ${L} \\
        --bqsr-recal-file ${meta.id}.recal.table \\
        -O ${meta.id}.recal.bam

    samtools index ${meta.id}.recal.bam
    rm -f ${meta.id}.recal.bai
    """
}
