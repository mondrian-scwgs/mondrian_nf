process FASTP {
    tag "$cell_id"
    label 'process_medium'

    input:
    tuple val(cell_id), path(r1_lanes), path(r2_lanes), val(trim_front1), val(trim_front2), val(adapter_r1), val(adapter_r2)

    output:
    tuple val(cell_id), path("${cell_id}_trimmed_R1.fastq.gz"), path("${cell_id}_trimmed_R2.fastq.gz"), emit: trimmed_fastqs
    tuple path("${cell_id}_fastp_report.html"), path("${cell_id}_fastp_report.json"), emit: reports

    script:
    // Values come from cuts.tsv as strings; '' and null both mean none.
    def front1 = (trim_front1 ?: '0').toString().toInteger()
    def front2 = (trim_front2 ?: '0').toString().toInteger()
    def adapter1 = adapter_r1 ? "--adapter_sequence ${adapter_r1}" : ''
    def adapter2 = adapter_r2 ? "--adapter_sequence_r2 ${adapter_r2}" : ''
    // fastp takes one file per end and detects gzip by the .gz name.
    """
    cat \$(printf '%s\\n' ${r1_lanes} | LC_ALL=C sort) > ${cell_id}_joined_R1.fastq.gz
    cat \$(printf '%s\\n' ${r2_lanes} | LC_ALL=C sort) > ${cell_id}_joined_R2.fastq.gz
    fastp \\
        --in1 ${cell_id}_joined_R1.fastq.gz \\
        --in2 ${cell_id}_joined_R2.fastq.gz \\
        --out1 ${cell_id}_trimmed_R1.fastq.gz \\
        --out2 ${cell_id}_trimmed_R2.fastq.gz \\
        --html ${cell_id}_fastp_report.html \\
        --json ${cell_id}_fastp_report.json \\
        --thread ${task.cpus} \\
        --detect_adapter_for_pe \\
        --length_required 20 \\
        --qualified_quality_phred 20 \\
        --cut_tail \\
        --cut_tail_mean_quality 20 \\
        --trim_front1 ${front1} \\
        --trim_front2 ${front2} \\
        ${adapter1} ${adapter2} \\
        --trim_poly_g
    rm -f ${cell_id}_joined_R1.fastq.gz ${cell_id}_joined_R2.fastq.gz
    """

    stub:
    """
    touch ${cell_id}_fastp_report.html ${cell_id}_fastp_report.json
    gzip < /dev/null > ${cell_id}_trimmed_R1.fastq.gz
    gzip < /dev/null > ${cell_id}_trimmed_R2.fastq.gz
    """
}
