process MULTIQC {
    label 'core'
    label 'process_single'
    publishDir "${params.outdir}/multiqc", mode: params.publish_dir_mode

    input:
    path '*'
    path config

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_report_data", emit: data

    script:
    """
    multiqc --force --config ${config} --filename multiqc_report.html .
    """
}
