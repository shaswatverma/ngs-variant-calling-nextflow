process BGZIP_TABIX {
    tag "${meta.id}"
    label 'core'
    label 'process_single'
    publishDir "${params.outdir}/annotation", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("${vcf}.gz"), path("${vcf}.gz.tbi"), emit: vcf

    script:
    """
    bgzip -c ${vcf} > ${vcf}.gz
    tabix -p vcf ${vcf}.gz
    """
}
