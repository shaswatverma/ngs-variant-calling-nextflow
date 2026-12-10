process GATK_CREATESEQDICT {
    tag "${fasta.name}"
    label 'core'
    label 'process_single'

    input:
    path fasta

    output:
    path "${fasta.baseName}.dict", emit: dict

    script:
    """
    gatk --java-options "-Xmx${task.memory.toGiga()}g" CreateSequenceDictionary \\
        -R ${fasta} \\
        -O ${fasta.baseName}.dict
    """
}
