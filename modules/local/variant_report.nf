process VARIANT_REPORT {
    tag "${meta.id}"
    label 'core'
    label 'process_single'
    publishDir "${params.outdir}/report", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(vcf), path(tbi), path(depth), path(benchmark)

    output:
    tuple val(meta), path("${meta.id}_*")       , emit: files
    tuple val(meta), path("${meta.id}_summary.md"), emit: summary

    script:
    def bm = benchmark ? "--benchmark ${benchmark}" : ''
    """
    variant_report.py \\
        --vcf ${vcf} \\
        --depth ${depth} \\
        ${bm} \\
        --sample ${meta.id} \\
        --outprefix ${meta.id}
    """
}
