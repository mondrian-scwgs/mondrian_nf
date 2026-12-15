nextflow.enable.dsl=2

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

        // Step 0: Generate @RG header lines from samplesheet
        GENERATE_RG_HEADER(samplesheet, sample_id)

        // Step 1: Add CB and RG tags to each cell's FASTQs (parallel per cell)
        ADD_CB_TO_FASTQ(fastqs_ch)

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
}
