process GATK_GENOTYPEGVCFS {
    tag "${meta.id}"
    label 'core'
    label 'process_low'

    input:
    tuple val(meta), path(gvcf), path(tbi)
    path fasta
    path fai
    path dict
    path intervals

    output:
    tuple val(meta), path("${meta.id}.raw.vcf.gz"), path("${meta.id}.raw.vcf.gz.tbi"), emit: vcf

    script:
    def L = intervals ? "-L ${intervals}" : ''
    """
    gatk --java-options "-Xmx${(task.memory.toGiga() * 0.8) as int}g" GenotypeGVCFs \\
        -R ${fasta} \\
        -V ${gvcf} \\
        ${L} \\
        -O ${meta.id}.raw.vcf.gz
    """
}
