nextflow.enable.dsl=2

// Bulk alignment that survives a failed plate. The modules refer to the step numbers below.

include { CHECK_LANES } from '../../modules/local/check_lanes'
include { ADD_CB_TO_FASTQ } from '../../modules/local/add_cb_to_fastq'
include { READINGS_SAMPLE; KRAKEN2_SAMPLE; PLATE_READINGS } from '../../modules/local/plate_readings'
include { FASTQC } from '../../modules/local/fastqc'
include { READ_CUTS } from '../../modules/local/read_cuts'
include { FASTP } from '../../modules/local/fastp'
include { GROUP_WELLS; GROUP_WELLS_FASTQ } from '../../modules/local/group_wells'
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
        kraken2_db                   // Kraken2 database directory (Standard-8)

    main:

        def lane_header = "cell_id\treadgroup_id\tstatus\treads_r1\treads_r2\treason\n"
        def bwa_indices = BwaUtils.getBwaIndices(primary_reference).collect { f -> file(f) }

        // Step 0: @RG header lines from the samplesheet
        GENERATE_RG_HEADER(samplesheet, sample_id)

        // Step 1: check every lane. A bad lane is named in the bad_lanes table and left out; the run goes on.
        CHECK_LANES(fastqs_ch)
        checked = CHECK_LANES.out.checked
            .map { c, rg, tsv -> [c, rg, tsv.text.split('\t', -1)[2].trim(), tsv.text] }

        // toSortedList emits [] when the channel is empty, so both tables always exist.
        lane_rows = checked.map { _c, _rg, _status, row -> row }.toSortedList()
        lane_check = lane_rows
            .map { rows -> lane_header + rows.join('') }
            .collectFile(name: "${sample_id}_lane_check.tsv", storeDir: params.output_dir)
        bad_lanes = checked.filter { lane -> lane[2] != 'ok' }.map { lane -> lane[3] }.toSortedList()
            .map { rows -> lane_header + rows.join('') }
            .collectFile(name: "${sample_id}_bad_lanes.tsv", storeDir: params.output_dir)

        // The original lane files, not copies passed through CHECK_LANES
        ok_lanes = fastqs_ch.join(
            checked.filter { lane -> lane[2] == 'ok' }.map { c, rg, _status, _row -> [c, rg] },
            by: [0, 1]
        )

        // CB and RG tags per lane
        ADD_CB_TO_FASTQ(ok_lanes)

        // [cell_id, [r1 lanes], [r2 lanes]]; the modules sort lanes by name themselves
        wells_ch = ADD_CB_TO_FASTQ.out.map { c, _rg, r1, r2 -> [c, r1, r2] }.groupTuple()

        // Step 2: two readings for the report. Nothing downstream waits on them.
        READINGS_SAMPLE(wells_ch)
        sample_r1 = READINGS_SAMPLE.out.sample.map { _c, r1, _r2 -> r1 }.collect()
        sample_r2 = READINGS_SAMPLE.out.sample.map { _c, _r1, r2 -> r2 }.collect()
        KRAKEN2_SAMPLE(sample_id, sample_r1, sample_r2, kraken2_db)
        PLATE_READINGS(
            sample_id,
            primary_reference_name,
            sample_r1,
            sample_r2,
            lane_check,
            primary_reference,
            bwa_indices,
            KRAKEN2_SAMPLE.out.report
        )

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

        // Step 4: whole wells in name order, up to reads_per_group reads per group
        GROUP_WELLS(sample_id, lane_check, params.reads_per_group)
        groups_ch = GROUP_WELLS.out.groups
            .splitCsv(header: true, sep: '\t')
            .map { r -> [r.well, r.group, r.group_reads as long] }
        // ponytail: groupTuple waits for every well's FASTP before the first group starts;
        // give it groupKey(group, wells in group) if that wait shows in run time.
        GROUP_WELLS_FASTQ(
            groups_ch.join(FASTP.out.trimmed_fastqs, failOnMismatch: true)
                .map { _w, g, _n, r1, r2 -> [g, r1, r2] }
                .groupTuple()
                .map { g, r1s, r2s -> [sample_id, g, r1s, r2s] }
        )

        // Step 5: BWA, unchanged
        BWA_MEM_BULK(
            GROUP_WELLS_FASTQ.out.fastqs,
            primary_reference,
            file(primary_reference + '.fai'),
            bwa_indices,
            GENERATE_RG_HEADER.out.header
        )

        // Step 6: sort, fixmate and the score filter, per group
        SAMTOOLS_SORT_FIXMATE(BWA_MEM_BULK.out)
        filter_counts = SAMTOOLS_SORT_FIXMATE.out.counts
            .collectFile(name: "${sample_id}_filter_counts.tsv", keepHeader: true, skip: 1, sort: { f -> f.name }, storeDir: params.output_dir)

        // Step 7: duplicate marking per group, memory from the group's reads, then one merge
        group_reads_ch = groups_ch.map { _w, g, n -> [g, n] }.unique()
        SAMTOOLS_MARKDUP_BARCODE(
            SAMTOOLS_SORT_FIXMATE.out.bam
                .map { sid, g, bam -> [g, sid, bam] }
                .join(group_reads_ch)
                .map { g, sid, bam, n -> [sid, g, n, bam] }
        )
        SAMTOOLS_MERGE_CHUNKS(SAMTOOLS_MARKDUP_BARCODE.out.marked.groupTuple())

        // Per-cell metrics from the plate BAM
        EXTRACT_PER_CELL_METRICS(SAMTOOLS_MERGE_CHUNKS.out.bam, samplesheet)

    emit:
        bam = SAMTOOLS_MERGE_CHUNKS.out.bam
        markdup_metrics = SAMTOOLS_MERGE_CHUNKS.out.metrics
        per_cell_metrics = EXTRACT_PER_CELL_METRICS.out.metrics
        fastp_reports = FASTP.out.reports
        plate_readings = PLATE_READINGS.out.readings
        bad_lanes = bad_lanes
        filter_counts = filter_counts
}
