nextflow.enable.dsl=2

include { CHECK_LANES } from '../../modules/local/check_lanes'
include { ADD_CB_TO_FASTQ } from '../../modules/local/add_cb_to_fastq'
include { SPLIT_CONCAT_FASTQS } from '../../modules/local/split_concat_fastqs'
include { FASTP } from '../../modules/local/fastp'
include { BWA_MEM_BULK } from '../../modules/local/bwa_mem_bulk'
include { SAMTOOLS_SORT_FIXMATE } from '../../modules/local/samtools_sort_fixmate'
include { SAMTOOLS_MERGE_CHUNKS } from '../../modules/local/samtools_merge_chunks'
include { SAMTOOLS_MARKDUP_BARCODE } from '../../modules/local/samtools_markdup_barcode'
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

        // Step 0: Generate @RG header lines from samplesheet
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

        // Add CB and RG tags to each cell's FASTQs (parallel per cell)
        ADD_CB_TO_FASTQ(ok_lanes)

        // Step 2: Collect tagged FASTQs, concatenate in sorted order, and split into chunks
        // Chunking allows all downstream steps (fastp, bwa, sort/fixmate)
        // to run in parallel. reads_per_chunk defaults to 5M read pairs if not set.
        tagged_r1 = ADD_CB_TO_FASTQ.out.map { cell_id, rg_id, r1, r2 -> r1 }.collect()
        tagged_r2 = ADD_CB_TO_FASTQ.out.map { cell_id, rg_id, r1, r2 -> r2 }.collect()
        SPLIT_CONCAT_FASTQS(tagged_r1, tagged_r2, sample_id, params.reads_per_chunk ?: 5_000_000)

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

        // Step 3: Adapter trimming per chunk
        FASTP(chunks_ch)

        // Step 4: BWA alignment per chunk with -C flag to preserve CB/RG tags and -H for @RG header
        BWA_MEM_BULK(
            FASTP.out.trimmed_fastqs,
            primary_reference,
            file(primary_reference + '.fai'),
            BwaUtils.getBwaIndices(primary_reference).collect { file(it) },
            GENERATE_RG_HEADER.out.header
        )

        // Step 5: Sort and prepare for duplicate marking (fixmate) per chunk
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
