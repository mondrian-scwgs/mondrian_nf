// Step 1: check one lane before any other step reads it.
// A bad lane is reported in the table and the task still exits 0.
process CHECK_LANES {
    tag "${cell_id}_${readgroup_id}"
    label 'process_low'

    input:
    tuple val(cell_id), val(readgroup_id), path(fastq1), path(fastq2)

    output:
    tuple val(cell_id), val(readgroup_id), path("${cell_id}_${readgroup_id}.lane_check.tsv"), emit: checked

    script:
    """
    reason=""
    add() { reason="\${reason:+\$reason; }\$1"; }
    for f in ${fastq1} ${fastq2}; do
        gzip -t "\$f" 2>/dev/null || add "gzip -t failed on \$f"
    done
    rc=0
    st=\$(seqkit stats -T -j 2 ${fastq1} ${fastq2}) || rc=\$?
    n1=\$(printf '%s\\n' "\$st" | awk -F'\\t' -v f=${fastq1} '\$1==f{print \$4}')
    n2=\$(printf '%s\\n' "\$st" | awk -F'\\t' -v f=${fastq2} '\$1==f{print \$4}')
    if [ "\$rc" != 0 ]; then add "seqkit stats failed"; fi
    if [ -z "\$n1" ] || [ -z "\$n2" ]; then add "no read count"; fi
    if [ "\$n1" = 0 ] || [ "\$n2" = 0 ]; then add "0 reads"; fi
    if [ -n "\$n1" ] && [ -n "\$n2" ] && [ "\$n1" != "\$n2" ]; then add "R1 \$n1 reads vs R2 \$n2 reads"; fi
    status=ok
    if [ -n "\$reason" ]; then status=bad; fi
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' ${cell_id} ${readgroup_id} \$status "\${n1:-NA}" "\${n2:-NA}" "\$reason" \\
        > ${cell_id}_${readgroup_id}.lane_check.tsv
    """

    stub:
    """
    if [ ! -s ${fastq1} ]; then
        printf '%s\\t%s\\tbad\\t0\\t0\\t0 reads\\n' ${cell_id} ${readgroup_id} > ${cell_id}_${readgroup_id}.lane_check.tsv
    else
        printf '%s\\t%s\\tok\\t1000\\t1000\\t\\n' ${cell_id} ${readgroup_id} > ${cell_id}_${readgroup_id}.lane_check.tsv
    fi
    """
}
