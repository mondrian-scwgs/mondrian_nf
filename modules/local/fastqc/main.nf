process FASTQC {
    tag "$cell_id"
    label 'process_low'

    input:
    tuple val(cell_id), path(r1_lanes), path(r2_lanes)

    output:
    tuple val(cell_id), path("${cell_id}_R1_fastqc_data.txt"), path("${cell_id}_R2_fastqc_data.txt"), emit: data
    path("adapter_list.txt"), emit: adapter_list

    script:
    // First 100,000 reads of each end of the lane-joined well; lanes in C name order.
    // No pipefail here: head closes the pipe on purpose.
    """
    set +o pipefail
    zcat \$(printf '%s\\n' ${r1_lanes} | LC_ALL=C sort) | head -n 400000 | gzip -1 > ${cell_id}_R1.fastq.gz
    zcat \$(printf '%s\\n' ${r2_lanes} | LC_ALL=C sort) | head -n 400000 | gzip -1 > ${cell_id}_R2.fastq.gz
    fastqc --nogroup --extract -t ${task.cpus} --outdir . ${cell_id}_R1.fastq.gz ${cell_id}_R2.fastq.gz
    mv ${cell_id}_R1_fastqc/fastqc_data.txt ${cell_id}_R1_fastqc_data.txt
    mv ${cell_id}_R2_fastqc/fastqc_data.txt ${cell_id}_R2_fastqc_data.txt
    cp "\$(dirname "\$(readlink -f "\$(command -v fastqc)")")/Configuration/adapter_list.txt" adapter_list.txt
    rm -rf ${cell_id}_R1.fastq.gz ${cell_id}_R2.fastq.gz ${cell_id}_R1_fastqc ${cell_id}_R2_fastqc
    """

    stub:
    """
    touch ${cell_id}_R1_fastqc_data.txt ${cell_id}_R2_fastqc_data.txt adapter_list.txt
    """
}
