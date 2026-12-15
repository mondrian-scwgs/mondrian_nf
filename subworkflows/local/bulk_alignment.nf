nextflow.enable.dsl=2

// Bulk alignment that survives a failed plate. The modules refer to the step numbers below.

include { CHECK_LANES } from '../../modules/local/check_lanes'
include { ADD_CB_TO_FASTQ } from '../../modules/local/add_cb_to_fastq'
include { FASTQC } from '../../modules/local/fastqc'
include { READ_CUTS } from '../../modules/local/read_cuts'
include { FASTP } from '../../modules/local/fastp'
include { SPLIT_CONCAT_FASTQS } from '../../modules/local/split_concat_fastqs'
include { BWA_MEM_BULK } from '../../modules/local/bwa_mem_bulk'
include { SAMTOOLS_SORT_FIXMATE } from '../../modules/local/samtools_sort_fixmate'
include { SAMTOOLS_MARKDUP_BARCODE } from '../../modules/local/samtools_markdup_barcode'
include { SAMTOOLS_MERGE_CHUNKS } from '../../modules/local/samtools_merge_chunks'
include { EXTRACT_PER_CELL_METRICS } from '../../modules/local/extract_per_cell_metrics'
include { GENERATE_RG_HEADER } from '../../modules/local/generate_rg_header'


workflow BULK_ALIGNMENT {

    take:
        fastqs_ch                    // Channel of [cell_id, readgroup_id, fastq1, fastq2]
        samplesheet                  // Path to extended samplesheet CSV
        primary_reference
        primary_reference_name
        sample_id

    main:

        def lane_header = "cell_id\treadgroup_id\tstatus\treads_r1\treads_r2\treason\n"
        def bwa_indices = BwaUtils.getBwaIndices(primary_reference).collect { f -> file(f) }

        // Step 0: @RG header lines from the samplesheet
        GENERATE_RG_HEADER(samplesheet, sample_id)

        // Step 1: check every lane. A bad lane is named in bad_lanes.tsv and left out; the run goes on.
        CHECK_LANES(fastqs_ch)
        checked = CHECK_LANES.out.checked
            .map { c, rg, tsv -> [c, rg, tsv.text.split('\t', -1)[2].trim(), tsv.text] }

        // toSortedList emits [] when the channel is empty, so both tables always exist.
        lane_rows = checked.map { _c, _rg, _status, row -> row }.toSortedList()
        lane_check = lane_rows
            .map { rows -> lane_header + rows.join('') }
            .collectFile(name: 'lane_check.tsv', storeDir: params.output_dir)
        bad_lanes = checked.filter { lane -> lane[2] != 'ok' }.map { lane -> lane[3] }.toSortedList()
            .map { rows -> lane_header + rows.join('') }
            .collectFile(name: 'bad_lanes.tsv', storeDir: params.output_dir)

        // The original lane files, not copies passed through CHECK_LANES
        ok_lanes = fastqs_ch.join(
            checked.filter { lane -> lane[2] == 'ok' }.map { c, rg, _status, _row -> [c, rg] },
            by: [0, 1]
        )

        // CB and RG tags per lane
        ADD_CB_TO_FASTQ(ok_lanes)

        // [cell_id, [r1 lanes], [r2 lanes]]; the modules sort lanes by name themselves
        wells_ch = ADD_CB_TO_FASTQ.out.map { c, _rg, r1, r2 -> [c, r1, r2] }.groupTuple()

        // Step 3: per-well trim, with the cut read from FastQC
        FASTQC(wells_ch)
        READ_CUTS(
            sample_id,
            FASTQC.out.data.flatMap { _c, r1, r2 -> [r1, r2] }.collect(),
            FASTQC.out.adapter_list.first()
        )
        cuts_ch = READ_CUTS.out.cuts
            .splitCsv(header: true, sep: '\t')
            .map { r -> [r.well, r.L1, r.L2, r.A1, r.A2] }
        FASTP(wells_ch.join(cuts_ch, failOnMismatch: true))

        // Step 4: join the trimmed wells in sorted order and split them into chunks
        trimmed_r1 = FASTP.out.trimmed_fastqs.map { _c, r1, _r2 -> r1 }.collect()
        trimmed_r2 = FASTP.out.trimmed_fastqs.map { _c, _r1, r2 -> r2 }.collect()
        SPLIT_CONCAT_FASTQS(trimmed_r1, trimmed_r2, sample_id, params.reads_per_chunk ?: 5_000_000)

        // Reshape the glob outputs into one channel item per chunk: tuple(sample_id, chunk_id, r1, r2)
        chunks_ch = SPLIT_CONCAT_FASTQS.out.chunks
            .flatMap { sid, r1_list, r2_list ->
                def r1s = (r1_list instanceof List ? r1_list : [r1_list]).sort { it.name }
                def r2s = (r2_list instanceof List ? r2_list : [r2_list]).sort { it.name }
                [r1s, r2s].transpose().collect { pair ->
                    def matcher = (pair[0].name =~ /_R1_chunk(\d+)/)
                    def chunk_id = matcher ? matcher[0][1] : '0001'
                    [sid, chunk_id, pair[0], pair[1]]
                }
            }

        // Step 5: BWA per chunk
        BWA_MEM_BULK(
            chunks_ch,
            primary_reference,
            file(primary_reference + '.fai'),
            bwa_indices,
            GENERATE_RG_HEADER.out.header
        )

        // Sort and prepare for duplicate marking, per chunk
        SAMTOOLS_SORT_FIXMATE(BWA_MEM_BULK.out)

        // Step 6: Merge all coordinate-sorted chunk BAMs per sample before markdup
        // markdup must see all reads for a sample to correctly identify duplicates
        merged_bam_ch = SAMTOOLS_SORT_FIXMATE.out
            .map { sid, chunk_id, bam -> [sid, bam] }
            .groupTuple()
        SAMTOOLS_MERGE_CHUNKS(merged_bam_ch)

        // Step 7: Mark duplicates with barcode awareness on the full merged BAM
        SAMTOOLS_MARKDUP_BARCODE(SAMTOOLS_MERGE_CHUNKS.out)

        // Step 8: Extract per-cell metrics from the merged BAM
        EXTRACT_PER_CELL_METRICS(SAMTOOLS_MARKDUP_BARCODE.out.bam, samplesheet)

    emit:
        bam = SAMTOOLS_MARKDUP_BARCODE.out.bam
        markdup_metrics = SAMTOOLS_MARKDUP_BARCODE.out.metrics
        per_cell_metrics = EXTRACT_PER_CELL_METRICS.out.metrics
        fastp_reports = FASTP.out.reports
        bad_lanes = bad_lanes
}
