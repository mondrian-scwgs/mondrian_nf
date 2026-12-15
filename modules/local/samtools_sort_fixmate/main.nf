// Step 6: after fixmate, a pair in which no primary mapped read has AS >= 30
// is rewritten as unmapped (flags 77/141, MAPQ 0) and kept, so per-cell totals don't change.
// Its secondary and supplementary records are dropped.

process SAMTOOLS_SORT_FIXMATE {
    tag "${sample_id}_chunk${chunk_id}"
    label 'process_high'

    input:
    tuple val(sample_id), val(chunk_id), path(aligned_sam)

    output:
    tuple val(sample_id), val(chunk_id), path("${sample_id}_chunk${chunk_id}_sorted.bam"), emit: bam
    path("${sample_id}_chunk${chunk_id}_filter_counts.tsv"), emit: counts

    script:
    def p = "${sample_id}_chunk${chunk_id}"
    """
    set -o pipefail

    # Name-sort for fixmate, then add mate score tags (required for markdup)
    samtools sort -n -@ ${task.cpus} -o ${p}_namesort.bam ${aligned_sam}
    samtools fixmate -m -@ ${task.cpus} ${p}_namesort.bam ${p}_fixmate.bam
    rm -f ${p}_namesort.bam

    # Names of pairs with at least one primary mapped read at AS >= 30.
    # uniq, not sort -u: fixmate output is name-grouped, and busybox sort holds everything in memory.
    samtools view -@ ${task.cpus} -F 0x904 -e '[AS] >= 30' ${p}_fixmate.bam | cut -f1 | uniq > ${p}_keep.txt

    # ponytail: view -N holds every kept name in memory (about 40 bytes per pair in the file, more in RAM);
    # fine at 5 million pairs per group, switch to a tag-based filter if groups grow far past that.
    samtools view -@ ${task.cpus} -b -N ${p}_keep.txt -U ${p}_fail.bam -o ${p}_pass.bam ${p}_fixmate.bam

    # reset drops @SQ and @CO from its header, so append its records as text, not as a BAM.
    {
        samtools view -h ${p}_pass.bam
        samtools reset -x AS,XS,NM,MD,SA,XA,MC,MQ,ms --no-PG -O sam ${p}_fail.bam | { grep -v '^@' || true; }
    } | samtools sort -@ ${task.cpus} -o ${p}_sorted.bam -

    primary_in=\$(samtools view -c -F 0x900 ${p}_fixmate.bam)
    primary_failed=\$(samtools view -c -F 0x900 ${p}_fail.bam)
    secondary_dropped=\$(( \$(samtools view -c ${p}_fail.bam) - primary_failed ))
    primary_out=\$(samtools view -c -F 0x900 ${p}_sorted.bam)
    kept_names=\$(wc -l < ${p}_keep.txt)
    printf 'sample_id\\tgroup\\tprimary_in\\tprimary_failed\\tsecondary_dropped\\tprimary_out\\n%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \\
        ${sample_id} ${chunk_id} \$primary_in \$primary_failed \$secondary_dropped \$primary_out > ${p}_filter_counts.tsv
    rm -f ${p}_fixmate.bam ${p}_keep.txt ${p}_pass.bam ${p}_fail.bam

    if [[ \$primary_in -ne \$primary_out || \$(( primary_out - primary_failed )) -ne \$(( 2 * kept_names )) ]]; then
        echo "score filter check failed: in \$primary_in out \$primary_out failed \$primary_failed kept names \$kept_names" >&2
        exit 1
    fi
    """

    stub:
    def p = "${sample_id}_chunk${chunk_id}"
    """
    touch ${p}_sorted.bam
    printf 'sample_id\\tgroup\\tprimary_in\\tprimary_failed\\tsecondary_dropped\\tprimary_out\\n%s\\t%s\\t0\\t0\\t0\\t0\\n' ${sample_id} ${chunk_id} > ${p}_filter_counts.tsv
    """
}
