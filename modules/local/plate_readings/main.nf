// Step 2: two readings of the plate from 1,000 reads per well.
// No threshold acts on them; they go to the report. A step that fails twice is skipped,
// so a missing report never stops the plate.

// 500 read pairs of one well. -2 keeps only the picked indices in memory.
process READINGS_SAMPLE {
    tag "$cell_id"
    errorStrategy { task.attempt == 1 ? 'retry' : 'ignore' }
    maxRetries 1
    label 'process_low'

    input:
    tuple val(cell_id), path(r1_lanes), path(r2_lanes)

    output:
    tuple val(cell_id), path("${cell_id}_sample_R1.fq.gz"), path("${cell_id}_sample_R2.fq.gz"), emit: sample

    script:
    """
    for k in 1 2; do
        if [ \$k = 1 ]; then lanes="${r1_lanes}"; else lanes="${r2_lanes}"; fi
        lanes=\$(printf '%s\\n' \$lanes | LC_ALL=C sort)
        if [ \$(printf '%s\\n' "\$lanes" | wc -l) = 1 ]; then
            src=\$lanes
        else
            src=joined_R\$k.fq.gz
            cat \$lanes > \$src
        fi
        seqkit sample2 -2 -n 500 -s 11 \$src -o ${cell_id}_sample_R\$k.fq.gz
        rm -f joined_R\$k.fq.gz
    done
    cmp <(seqkit seq -n -i ${cell_id}_sample_R1.fq.gz) <(seqkit seq -n -i ${cell_id}_sample_R2.fq.gz) \\
        || { echo "sample read names differ between R1 and R2 in ${cell_id}" >&2; exit 1; }
    """

    stub:
    """
    echo | gzip > ${cell_id}_sample_R1.fq.gz
    echo | gzip > ${cell_id}_sample_R2.fq.gz
    """
}

// Kraken2 on the joined sample of all wells; Standard-8 loads 8 GB.
process KRAKEN2_SAMPLE {
    tag "$sample_id"
    errorStrategy { task.attempt == 1 ? 'retry' : 'ignore' }
    maxRetries 1
    cpus 4
    memory { 16.GB * task.attempt }
    time 2.h

    input:
    val(sample_id)
    path(sample_r1)
    path(sample_r2)
    path(kraken2_db)

    output:
    path("${sample_id}_kraken2.report"), emit: report

    script:
    """
    cat \$(printf '%s\\n' ${sample_r1} | LC_ALL=C sort) > all_R1.fq.gz
    cat \$(printf '%s\\n' ${sample_r2} | LC_ALL=C sort) > all_R2.fq.gz
    kraken2 --db ${kraken2_db} --threads ${task.cpus} --paired --gzip-compressed \\
        --report ${sample_id}_kraken2.report --output - all_R1.fq.gz all_R2.fq.gz
    rm all_R1.fq.gz all_R2.fq.gz
    """

    stub:
    """
    printf '100.00\\t1000\\t1000\\tU\\t0\\tunclassified\\n' > ${sample_id}_kraken2.report
    """
}

// Reference share (BWA, weighted by well) and contaminant share (Kraken2, outside Chordata).
process PLATE_READINGS {
    tag "$sample_id"
    errorStrategy { task.attempt == 1 ? 'retry' : 'ignore' }
    maxRetries 1
    label 'process_medium'

    input:
    val(sample_id)
    val(reference_name)
    path(sample_r1)
    path(sample_r2)
    path(lane_check)
    path(reference)
    path(bwa_indices)
    path(kraken_report)

    output:
    path("${sample_id}_plate_readings.tsv"), emit: readings

    script:
    """
    set -o pipefail
    cat \$(printf '%s\\n' ${sample_r1} | LC_ALL=C sort) > all_R1.fq.gz
    cat \$(printf '%s\\n' ${sample_r2} | LC_ALL=C sort) > all_R2.fq.gz
    bwa mem -C -M -K 80000000 -t ${task.cpus} ${reference} all_R1.fq.gz all_R2.fq.gz \\
        | plate_readings.py --lane-check ${lane_check} --kraken-report ${kraken_report} \\
            --reference-name '${reference_name}' --output ${sample_id}_plate_readings.tsv
    rm all_R1.fq.gz all_R2.fq.gz
    """

    stub:
    """
    printf 'reading\\tname\\tvalue\\nsample_pairs\\t\\t1000\\nreference_share_pct\\t%s\\t99.00\\ncontaminant_share_pct\\toutside Chordata\\t0.00\\n' '${reference_name}' > ${sample_id}_plate_readings.tsv
    """
}
