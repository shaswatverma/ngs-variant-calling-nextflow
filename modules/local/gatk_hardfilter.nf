/*
 * GATK-recommended hard filters (used when a cohort is too small for VQSR /
 * CNN scoring). SNPs and indels get different thresholds, so they are split,
 * filtered separately and merged back.
 */
process GATK_HARDFILTER {
    tag "${meta.id}"
    label 'core'
    label 'process_low'
    publishDir "${params.outdir}/variants/filtered", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"), path("${meta.id}.filtered.vcf.gz.tbi"), emit: vcf

    script:
    def j = "--java-options -Xmx${(task.memory.toGiga() * 0.8) as int}g"
    """
    gatk ${j} SelectVariants -R ${fasta} -V ${vcf} --select-type-to-include SNP   -O snps.vcf.gz
    gatk ${j} SelectVariants -R ${fasta} -V ${vcf} --select-type-to-include INDEL --select-type-to-include MIXED -O indels.vcf.gz

    gatk ${j} VariantFiltration -R ${fasta} -V snps.vcf.gz -O snps.filtered.vcf.gz \\
        -filter "QD < 2.0"              --filter-name "QD2"     \\
        -filter "QUAL < 30.0"           --filter-name "QUAL30"  \\
        -filter "SOR > 3.0"             --filter-name "SOR3"    \\
        -filter "FS > 60.0"             --filter-name "FS60"    \\
        -filter "MQ < 40.0"             --filter-name "MQ40"    \\
        -filter "MQRankSum < -12.5"     --filter-name "MQRankSum-12.5" \\
        -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8"

    gatk ${j} VariantFiltration -R ${fasta} -V indels.vcf.gz -O indels.filtered.vcf.gz \\
        -filter "QD < 2.0"               --filter-name "QD2"     \\
        -filter "QUAL < 30.0"            --filter-name "QUAL30"  \\
        -filter "FS > 200.0"             --filter-name "FS200"   \\
        -filter "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20"

    gatk ${j} MergeVcfs \\
        -I snps.filtered.vcf.gz -I indels.filtered.vcf.gz \\
        -O ${meta.id}.filtered.vcf.gz
    """
}
