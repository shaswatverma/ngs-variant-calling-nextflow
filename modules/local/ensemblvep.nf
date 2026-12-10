/*
 * Offline Ensembl VEP: transcript models come from a GFF3 (no 15 GB cache
 * needed), HGVS from the reference FASTA, and clinical significance from a
 * ClinVar VCF via --custom.
 */
process ENSEMBLVEP {
    tag "${meta.id}"
    label 'vep'
    label 'process_medium'
    publishDir "${params.outdir}/annotation", mode: params.publish_dir_mode, pattern: "*.{html,txt}"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta
    path fai
    tuple path(gff), path(gff_tbi)
    tuple path(clinvar), path(clinvar_tbi)

    output:
    tuple val(meta), path("${meta.id}.vep.vcf")           , emit: vcf
    tuple val(meta), path("${meta.id}.vep_summary.html")  , emit: stats
    tuple val(meta), path("${meta.id}.vep_warnings.txt")  , emit: warnings, optional: true

    script:
    def source = gff ? "--gff ${gff}" : "--database"   // GFF3 = offline; --database = online fallback
    def cv     = clinvar ? "--custom file=${clinvar},short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN" : ''
    """
    vep \\
        --input_file ${vcf} \\
        --output_file ${meta.id}.vep.vcf \\
        --vcf \\
        --format vcf \\
        ${source} \\
        --fasta ${fasta} \\
        ${cv} \\
        --assembly ${params.vep_assembly} \\
        --species homo_sapiens \\
        --symbol --hgvs --numbers --biotype --variant_class \\
        --pick_allele_gene \\
        --fork ${task.cpus} \\
        --stats_file ${meta.id}.vep_summary.html \\
        --warning_file ${meta.id}.vep_warnings.txt \\
        --no_check_variants_order \\
        --force_overwrite
    """
}
