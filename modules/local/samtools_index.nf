process SAMTOOLS_INDEX {
    tag "${meta.id}"
    label 'core'
    label 'process_low'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path(bam), path("${bam}.bai"), emit: bam_bai

    script:
    """
    samtools index -@ ${task.cpus} ${bam}
    """
}
