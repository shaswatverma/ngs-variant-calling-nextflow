process GATK_MARKDUPLICATES {
    tag "${meta.id}"
    label 'core'
    label 'process_medium'
    publishDir "${params.outdir}/alignment", mode: params.publish_dir_mode, pattern: "*.{bam,bai}", enabled: !params.known_sites
    publishDir "${params.outdir}/qc/markduplicates", mode: params.publish_dir_mode, pattern: "*.metrics.txt"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.md.bam"), path("${meta.id}.md.bam.bai"), emit: bam_bai
    tuple val(meta), path("${meta.id}.md.metrics.txt")                        , emit: metrics

    script:
    """
    gatk --java-options "-Xmx${(task.memory.toGiga() * 0.8) as int}g" MarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${meta.id}.md.bam \\
        --METRICS_FILE ${meta.id}.md.metrics.txt \\
        --CREATE_INDEX false \\
        --VALIDATION_STRINGENCY LENIENT \\
        --TMP_DIR .

    samtools index ${meta.id}.md.bam
    """
}
