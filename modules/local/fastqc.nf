process FASTQC {
    tag "${meta.id}"
    label 'core'
    label 'process_low'
    publishDir "${params.outdir}/qc/fastqc", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.zip") , emit: zip

    script:
    """
    fastqc --quiet --threads ${task.cpus} ${reads}
    """
}
