/*
 * Align with BWA-MEM and pipe straight into samtools sort, so the large
 * unsorted SAM never touches disk. A read group is required by GATK.
 */
process BWA_MEM_SORT {
    tag "${meta.id}"
    label 'core'
    label 'process_high'

    input:
    tuple val(meta), path(reads)
    path index
    path fasta

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), emit: bam

    script:
    def rg = "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tLB:${meta.id}_lib\\tPL:ILLUMINA"
    def sort_threads = Math.max(1, (task.cpus as int).intdiv(4))
    """
    INDEX=\$(find -L ${index}/ -name "*.amb" | sed 's/\\.amb\$//')

    bwa mem \\
        -t ${task.cpus} \\
        -K 100000000 -Y \\
        -R "${rg}" \\
        \$INDEX \\
        ${reads[0]} ${reads[1]} \\
    | samtools sort \\
        -@ ${sort_threads} \\
        -m 768M \\
        -o ${meta.id}.sorted.bam \\
        -
    """
}
