/*
 * Compare PASS calls against the Genome in a Bottle truth set inside GIAB
 * high-confidence regions (intersected with the analysed intervals).
 * Matching is allele-exact after normalisation (chrom/pos/ref/alt) plus a
 * genotype-concordance check -- a lightweight stand-in for hap.py.
 */
process BENCHMARK_GIAB {
    tag "${meta.id}"
    label 'core'
    label 'process_low'
    publishDir "${params.outdir}/benchmark", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(truth_vcf), path(truth_tbi), path(truth_bed)
    path fasta
    path fai
    path intervals

    output:
    tuple val(meta), path("${meta.id}.benchmark.tsv"), emit: metrics
    tuple val(meta), path("${meta.id}.benchmark_*.vcf.gz"), emit: vcfs

    script:
    def sample = params.truth_sample ? "-s ${params.truth_sample}" : ''
    """
    # evaluation region = GIAB confident regions (n) analysed intervals
    if [ -n "${intervals}" ] && [ -s "${intervals}" ]; then
        bedtools intersect -a ${truth_bed} -b ${intervals} | sort -k1,1 -k2,2n > eval.bed
    else
        sort -k1,1 -k2,2n ${truth_bed} > eval.bed
    fi

    bcftools view ${sample} -R eval.bed ${truth_vcf} -Ou \\
      | bcftools view -T eval.bed -e 'GT="ref" || GT~"\\."' -Ou \\
      | bcftools norm -m -any -f ${fasta} -Ou | bcftools sort -Oz -o ${meta.id}.benchmark_truth.vcf.gz
    bcftools view -T eval.bed -e 'GT="ref" || GT~"\\."' ${vcf} -Oz -o ${meta.id}.benchmark_query.vcf.gz

    benchmark_vcf.py \\
        --truth ${meta.id}.benchmark_truth.vcf.gz \\
        --query ${meta.id}.benchmark_query.vcf.gz \\
        --bed eval.bed \\
        --sample ${meta.id} \\
        --out ${meta.id}.benchmark.tsv
    """
}
