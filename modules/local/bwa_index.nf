process BWA_INDEX {
    tag "${fasta.name}"
    label 'core'
    label 'process_medium'

    input:
    path fasta

    output:
    path "bwa_index", emit: index

    script:
    """
    mkdir -p bwa_index
    bwa index -p bwa_index/${fasta.baseName} ${fasta}
    """
}
