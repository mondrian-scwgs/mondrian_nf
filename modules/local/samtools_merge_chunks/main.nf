// Step 7: merge the per-group duplicate-marked BAMs into the plate BAM.

process SAMTOOLS_MERGE_CHUNKS {
    tag "$sample_id"
    label 'process_high'

    input:
    tuple val(sample_id), path(bam_chunks), path(metrics_chunks)

    output:
    tuple val(sample_id), path("${sample_id}_markdup.bam"), path("${sample_id}_markdup.bam.bai"), emit: bam
    path("${sample_id}_markdup_metrics.txt"), emit: metrics

    script:
    """
    bam_files=( ${bam_chunks} )

    if [[ \${#bam_files[@]} -eq 1 ]]; then
        cp "\${bam_files[0]}" ${sample_id}_markdup.bam
    else
        samtools merge \\
            -@ ${task.cpus} \\
            -f \\
            -c -p \\
            ${sample_id}_merged_tmp.bam \\
            ${bam_chunks}

        samtools view -H ${sample_id}_merged_tmp.bam | awk '!seen[\$0]++' > deduped_header.sam
        samtools reheader deduped_header.sam ${sample_id}_merged_tmp.bam > ${sample_id}_markdup.bam
        rm ${sample_id}_merged_tmp.bam deduped_header.sam
    fi
    samtools index -@ ${task.cpus} ${sample_id}_markdup.bam

    # Plate metrics: per-group counts summed line by line.
    # COMMAND and ESTIMATED_LIBRARY_SIZE are left out: they do not add up.
    awk -F': ' '\$1 == "COMMAND" || \$1 == "ESTIMATED_LIBRARY_SIZE" || NF < 2 { next }
        !(\$1 in sum) { order[++n] = \$1 }
        { sum[\$1] += \$2 }
        END { for (i = 1; i <= n; i++) print order[i] ": " sum[order[i]] }' \\
        ${metrics_chunks} > ${sample_id}_markdup_metrics.txt
    """

    stub:
    """
    touch ${sample_id}_markdup.bam ${sample_id}_markdup.bam.bai
    cat ${metrics_chunks} > ${sample_id}_markdup_metrics.txt
    """
}
