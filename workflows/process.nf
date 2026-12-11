// --module process: FASTQ -> filtered BAM -> tracks, peaks, consensus + replicable peaks, QC, PDF.

include { readSamplesheet; consensusGroups }                                    from '../utils/samplesheet'
include { PREPARE_GENOME }                                                      from '../subworkflows/local/prepare_genome'
include { ALIGN_READS }                                                         from '../subworkflows/local/align_reads'
include { SPIKEIN_SCALING }                                                     from '../subworkflows/local/spikein_scaling'
include { TRACKS_AND_PEAKS }                                                    from '../subworkflows/local/tracks_and_peaks'
include { CONSENSUS_PEAKS }                                                     from '../subworkflows/local/consensus_peaks'
include { SAMPLE_STATS; DEEPTOOLS_QC; COMPUTEMATRIX_TSS; COMPUTEMATRIX_PEAKS; MULTIQC } from '../modules/local/qc'
include { PLOT_QC; PLOT_SIGNAL; COLLECT_PLOTS }                                 from '../modules/local/plots'

workflow PROCESS {
    take:
    date

    main:
    def samples     = readSamplesheet(params.input, true)
    def chrom_sizes = file(params.chrom_sizes)
    def blacklist   = params.blacklist ? file(params.blacklist) : []

    PREPARE_GENOME()
    ALIGN_READS(channel.fromList(samples), PREPARE_GENOME.out.index, chrom_sizes, blacklist)
    SPIKEIN_SCALING(ALIGN_READS.out.trimmed, PREPARE_GENOME.out.spikein_index)
    TRACKS_AND_PEAKS(ALIGN_READS.out.bam, ALIGN_READS.out.fragments, SPIKEIN_SCALING.out.scale, chrom_sizes)
    CONSENSUS_PEAKS(TRACKS_AND_PEAKS.out.macs3_peaks, TRACKS_AND_PEAKS.out.macs3_relaxed, consensusGroups(samples))
    ch_consensus = CONSENSUS_PEAKS.out.consensus

    // ---------------- signal matrices ----------------
    ch_bw_sorted = TRACKS_AND_PEAKS.out.bigwig
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .map { lst -> [lst.collect { r -> r[0].id }, lst.collect { r -> r[1] }] }
    COMPUTEMATRIX_TSS(ch_bw_sorted, PREPARE_GENOME.out.tss)

    ch_bw_by_id = TRACKS_AND_PEAKS.out.bigwig.map { m, b -> [m.id, b] }
    ch_group_bw = ch_consensus
        .flatMap { key, info, _c -> info.samples.collect { id -> [id, groupKey(key, info.samples.size())] } }
        .combine(ch_bw_by_id, by: 0)
        .map { id, k, bw -> [k, [id, bw]] }
        .groupTuple()
        .map { k, items ->
            def s = items.sort { a, b -> a[0] <=> b[0] }
            [k.toString(), s.collect { r -> r[0] }, s.collect { r -> r[1] }]
        }
    COMPUTEMATRIX_PEAKS(
        ch_consensus.map { key, info, c -> [key, info, c] }
            .join(ch_group_bw)
    )

    // ---------------- QC tables ----------------
    ch_bam_sorted = ALIGN_READS.out.bam
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .map { lst -> [lst.collect { r -> r[0].id }, lst.collect { r -> r[1] }, lst.collect { r -> r[2] }] }
    DEEPTOOLS_QC(ch_bam_sorted)

    SAMPLE_STATS(
        ALIGN_READS.out.fragments.map { m, f -> [m.id, m, f] }
            .join(ALIGN_READS.out.align_log.map { m, l -> [m.id, l] })
            .join(ALIGN_READS.out.dup_metrics.map { m, d -> [m.id, d] })
            .join(TRACKS_AND_PEAKS.out.macs3_peaks.map { m, p -> [m.id, p] }, remainder: true)
            .join(TRACKS_AND_PEAKS.out.seacr_peaks.map { m, p -> [m.id, p] }, remainder: true)
            .join(SPIKEIN_SCALING.out.scale)
            .map { _id, m, f, l, d, p, s, n, sf -> [m, f, l, d, p ?: [], s ?: [], n, sf ?: 'NA'] }
    )

    MULTIQC(
        ALIGN_READS.out.fastqc_zip.flatten()
            .mix(ALIGN_READS.out.trim_report.flatten())
            .mix(ALIGN_READS.out.align_log.map { _m, l -> l })
            .mix(ALIGN_READS.out.dup_metrics.map { _m, d -> d })
            .collect()
    )

    // ---------------- figures -> plot/plots_DDMMYY.pdf ----------------
    PLOT_QC(
        SAMPLE_STATS.out.csv.collect(),
        ALIGN_READS.out.fraglen.map { _m, f -> f }.collect(),
        ALIGN_READS.out.preseq.map { _m, c -> c }.collect(),
        DEEPTOOLS_QC.out.fingerprint,
        DEEPTOOLS_QC.out.counts,
        TRACKS_AND_PEAKS.out.macs3_peaks.mix(TRACKS_AND_PEAKS.out.seacr_peaks).map { _m, p -> p }.collect().ifEmpty([])
    )
    PLOT_SIGNAL(
        COMPUTEMATRIX_TSS.out.matrix,
        COMPUTEMATRIX_PEAKS.out.matrix.map { _k, mtx -> mtx }.collect().ifEmpty([])
    )
    COLLECT_PLOTS(
        PLOT_QC.out.rds.mix(PLOT_SIGNAL.out.rds).collect().map { r -> tuple('', r) },
        date,
        'CUT&Tag processing'
    )
}
