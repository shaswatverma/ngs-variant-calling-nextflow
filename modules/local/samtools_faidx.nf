process SAMTOOLS_FAIDX {
    tag "${fasta.name}"
    label 'core'
    label 'process_single'

    input:
    path fasta

    output:
    path "${fasta}.fai", emit: fai

    script:
    """
    samtools faidx ${fasta}
    """
}
