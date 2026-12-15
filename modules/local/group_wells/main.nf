// Step 4: group whole wells, in name order, up to reads_per_group reads per group.
// Replaces SPLIT_CONCAT_FASTQS, which cut wells; per-group duplicate marking needs whole wells.

process GROUP_WELLS {
    tag "$sample_id"
    label 'process_low'

    input:
    val(sample_id)
    path(lane_check)       // lane_check.tsv with header: cell_id, readgroup_id, status, reads_r1, reads_r2, reason
    val(reads_per_group)   // reads, not pairs: 10000000 = 5 million read pairs

    output:
    path("${sample_id}_groups.tsv"), emit: groups   // well, reads, group (0000...), group_reads

    script:
    """
    group_wells.py --lane-check ${lane_check} --reads-per-group ${reads_per_group} --out ${sample_id}_groups.tsv
    """

    stub:
    """
    # A stub lane_check from upstream may hold no ok lane; give Wire one group then.
    group_wells.py --lane-check ${lane_check} --reads-per-group ${reads_per_group} --out ${sample_id}_groups.tsv \\
        || printf 'well\\treads\\tgroup\\tgroup_reads\\nstub\\t2\\t0000\\t2\\n' > ${sample_id}_groups.tsv
    """
}

process GROUP_WELLS_FASTQ {
    tag "${sample_id}_chunk${chunk_id}"
    label 'process_low'

    input:
    tuple val(sample_id), val(chunk_id), path(r1s), path(r2s)   // ${cell_id}_trimmed_R1.fastq.gz / _R2

    output:
    tuple val(sample_id), val(chunk_id), path("${sample_id}_chunk${chunk_id}_R1.fastq.gz"), path("${sample_id}_chunk${chunk_id}_R2.fastq.gz"), emit: fastqs

    script:
    """
    set -o pipefail
    # Same name order for both ends; the channel order is not trusted.
    r1=( \$(printf '%s\\n' ${r1s} | LC_ALL=C sort) )
    r2=( \$(printf '%s\\n' ${r2s} | LC_ALL=C sort) )
    if [[ \${#r1[@]} -ne \${#r2[@]} ]]; then
        echo "group ${chunk_id}: \${#r1[@]} R1 files but \${#r2[@]} R2 files" >&2; exit 1
    fi
    if [[ "\$(printf '%s\\n' "\${r1[@]}" | sed 's/_R1\\.fastq\\.gz\$//')" != "\$(printf '%s\\n' "\${r2[@]}" | sed 's/_R2\\.fastq\\.gz\$//')" ]]; then
        echo "group ${chunk_id}: R1 and R2 file names do not pair up" >&2; exit 1
    fi
    cat "\${r1[@]}" > ${sample_id}_chunk${chunk_id}_R1.fastq.gz
    cat "\${r2[@]}" > ${sample_id}_chunk${chunk_id}_R2.fastq.gz
    """

    stub:
    """
    touch ${sample_id}_chunk${chunk_id}_R1.fastq.gz ${sample_id}_chunk${chunk_id}_R2.fastq.gz
    """
}
