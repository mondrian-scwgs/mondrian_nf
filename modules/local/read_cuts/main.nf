process READ_CUTS {
    tag "$sample_id"
    label 'process_low'

    input:
    val(sample_id)
    path(fastqc_data)
    path(adapter_list)

    output:
    path("${sample_id}_cuts.tsv"), emit: cuts

    script:
    // The cut and adapter rule lives only in bin/read_cuts.py.
    """
    read_cuts.py --adapter-list ${adapter_list} --sample-reads 100000 --out ${sample_id}_cuts.tsv *_fastqc_data.txt
    """

    stub:
    """
    read_cuts.py --adapter-list ${adapter_list} --sample-reads 100000 --out ${sample_id}_cuts.tsv *_fastqc_data.txt
    """
}
