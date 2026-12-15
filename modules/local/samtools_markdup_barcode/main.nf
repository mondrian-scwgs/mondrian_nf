// Step 7: mark duplicates per group of whole wells, the well (CB) as the barcode.
// No label: withLabel in conf/base.config would override the memory rule below.

process SAMTOOLS_MARKDUP_BARCODE {
    tag "${sample_id}_chunk${chunk_id}"
    cpus 4
    time { 8.h * task.attempt }
    // 1 GB + 0.8 GB per million reads in the group (measured on test plates)
    memory { 1.GB * ((1 + 0.8 * (group_reads as long) / 1e6) * task.attempt) }

    input:
    tuple val(sample_id), val(chunk_id), val(group_reads), path(sorted_bam)

    output:
    tuple val(sample_id), path("${sample_id}_chunk${chunk_id}_markdup.bam"), path("${sample_id}_chunk${chunk_id}_markdup_metrics.txt"), emit: marked

    script:
    """
    samtools markdup \\
        -@ ${task.cpus} \\
        -s \\
        -f ${sample_id}_chunk${chunk_id}_markdup_metrics.txt \\
        --barcode-tag CB \\
        ${sorted_bam} \\
        ${sample_id}_chunk${chunk_id}_markdup.bam
    """

    stub:
    """
    touch ${sample_id}_chunk${chunk_id}_markdup.bam
    echo "memory: ${task.memory}" > ${sample_id}_chunk${chunk_id}_markdup_metrics.txt
    """
}
