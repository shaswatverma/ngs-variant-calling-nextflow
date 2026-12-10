process GATK_HAPLOTYPECALLER {
    tag "${meta.id}"
    label 'core'
    label 'process_medium'
    publishDir "${params.outdir}/variants/gvcf", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai
    path dict
    path intervals

    output:
    tuple val(meta), path("${meta.id}.g.vcf.gz"), path("${meta.id}.g.vcf.gz.tbi"), emit: gvcf

    script:
    def L = intervals ? "-L ${intervals} --interval-padding 100" : ''
    """
    gatk --java-options "-Xmx${(task.memory.toGiga() * 0.8) as int}g" HaplotypeCaller \\
        -R ${fasta} \\
        -I ${bam} \\
        ${L} \\
        -ERC GVCF \\
        --native-pair-hmm-threads ${task.cpus} \\
        -O ${meta.id}.g.vcf.gz
    """
}
