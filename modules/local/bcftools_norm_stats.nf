/*
 * Keep PASS calls, split multi-allelics and left-align indels so every
 * downstream step (annotation, truth comparison) sees one canonical form.
 */
process BCFTOOLS_NORM_STATS {
    tag "${meta.id}"
    label 'core'
    label 'process_low'
    publishDir "${params.outdir}/variants/final", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.id}.pass.norm.vcf.gz"), path("${meta.id}.pass.norm.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.id}.bcftools_stats.txt")                                       , emit: stats

    script:
    """
    bcftools view -f PASS ${vcf} -Ou \\
    | bcftools norm -m -any -f ${fasta} -Ou \\
    | bcftools sort -Oz -o ${meta.id}.pass.norm.vcf.gz
    tabix -p vcf ${meta.id}.pass.norm.vcf.gz

    bcftools stats -F ${fasta} -s - ${meta.id}.pass.norm.vcf.gz > ${meta.id}.bcftools_stats.txt
    """
}
