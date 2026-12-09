// Main processing module: FASTQ -> filtered BAM -> tracks, peaks, consensus + replicable peaks, QC, PDF.

include { readSamplesheet; consensusGroups; refPath; spikeinRef; spikeinEnabled } from '../subworkflows/local/utils'
include { FASTQC; TRIMGALORE; BOWTIE2_BUILD; BOWTIE2_ALIGN; BOWTIE2_SPIKEIN }       from '../modules/local/reads'
include { BOWTIE2_BUILD as BOWTIE2_BUILD_SPIKEIN }                                 from '../modules/local/reads'
include { SPIKEIN_FILTER; PICARD_MARKDUP; SAMTOOLS_FILTER; PRESEQ }                from '../modules/local/bam'
include { BAMCOVERAGE; BEDGRAPH; MACS3_CALLPEAK; SEACR }                           from '../modules/local/signal'
include { IDR_CONSENSUS; BROAD_CONSENSUS; REPLICABLE_PEAKS; MAKE_TXDB } from '../modules/local/consensus'
include { SAMPLE_STATS; DEEPTOOLS_QC; COMPUTEMATRIX_TSS; COMPUTEMATRIX_PEAKS; MULTIQC } from '../modules/local/qc'
include { PLOT_QC; PLOT_SIGNAL; COLLECT_PLOTS }                     from '../modules/local/plots'

workflow PROCESS {
    take:
    date

    main:
    def samples = readSamplesheet(params.input, true)
    def groups  = consensusGroups(samples)
    // sample id -> consensus group keys it belongs to
    def groupsOf = [:]
    groups.each { k, g -> g.samples.each { id -> groupsOf[id] = (groupsOf[id] ?: []) + [k] } }

    ch_reads = channel.fromList(samples)

    // ---------------- references ----------------
    def chrom_sizes = file(refPath('chrom_sizes'), checkIfExists: true)
    def blacklist   = refPath('blacklist') ? file(refPath('blacklist'), checkIfExists: true) : []
    def gtf         = file(refPath('gtf'), checkIfExists: true)
    def fasta       = refPath('fasta') ? file(refPath('fasta'), checkIfExists: true) : null

    if (refPath('bowtie2')) {
        ch_index = channel.value(file(refPath('bowtie2'), checkIfExists: true))
    } else {
        ch_index = BOWTIE2_BUILD(fasta).index
    }
    MAKE_TXDB(gtf)

    // ---------------- reads -> filtered BAM ----------------
    FASTQC(ch_reads)
    TRIMGALORE(ch_reads)
    BOWTIE2_ALIGN(TRIMGALORE.out.reads, ch_index, '')
    PICARD_MARKDUP(BOWTIE2_ALIGN.out.bam)
    PRESEQ(BOWTIE2_ALIGN.out.bam)
    SAMTOOLS_FILTER(PICARD_MARKDUP.out.bam, chrom_sizes, blacklist)

    // ---------------- optional spike-in -> [id, spike_fragments | 'NA', scale_factor | 0] ----------------
    if (spikeinEnabled()) {
        if (spikeinRef('bowtie2')) {
            ch_sp_index = channel.value(file(spikeinRef('bowtie2'), checkIfExists: true))
        } else {
            ch_sp_index = BOWTIE2_BUILD_SPIKEIN(file(spikeinRef('fasta'), checkIfExists: true)).index
        }
        BOWTIE2_SPIKEIN(TRIMGALORE.out.reads, ch_sp_index, '--no-overlap --no-dovetail')
        SPIKEIN_FILTER(BOWTIE2_SPIKEIN.out.bam)
        ch_sf = SPIKEIN_FILTER.out.count
            .map { m, n -> [m.id, n as long] }
            .toList()
            .flatMap { lst ->
                def low = lst.findAll { r -> r[1] < (params.spikein_min_reads as long) }
                if (low) {
                    error("Too few spike-in fragments (< ${params.spikein_min_reads}) for: " +
                          low.collect { r -> "${r[0]} (${r[1]})" }.join(', ') +
                          '. Rerun without --spikein_genome or lower --spikein_min_reads.')
                }
                lst.collect { r -> [r[0], r[1], (params.spikein_constant as double) / r[1]] }
            }
    } else {
        ch_sf = ch_reads.map { m, r -> [m.id, 'NA', 0] }
    }

    // ---------------- tracks ----------------
    ch_bam = SAMTOOLS_FILTER.out.bam
    BAMCOVERAGE(
        ch_bam.map { m, b, i -> [m.id, m, b, i] }.join(ch_sf).map { id, m, b, i, n, sf -> [m, b, i, sf] }
    )
    BEDGRAPH(
        SAMTOOLS_FILTER.out.fragments.map { m, f -> [m.id, m, f] }.join(ch_sf).map { id, m, f, n, sf -> [m, f, sf] },
        chrom_sizes
    )

    // ---------------- per-sample peaks (settings from meta.peak_type) ----------------
    def none = channel.of(['__none__', []])
    ch_frag_ctrl = SAMTOOLS_FILTER.out.fragments.map { m, f -> [m.id, f] }.mix(none)
    MACS3_CALLPEAK(
        SAMTOOLS_FILTER.out.fragments
            .filter { m, f -> m.target_type != 'control' }
            .map { m, f -> [m.control ?: '__none__', m, f] }
            .combine(ch_frag_ctrl, by: 0)
            .map { k, m, f, c -> [m, f, c] },
        refPath('gsize')
    )
    ch_bg_ctrl = BEDGRAPH.out.bedgraph.map { m, b -> [m.id, b] }.mix(none)
    SEACR(
        BEDGRAPH.out.bedgraph
            .filter { m, b -> m.target_type != 'control' }
            .map { m, b -> [m.control ?: '__none__', m, b] }
            .combine(ch_bg_ctrl, by: 0)
            .map { k, m, b, c -> [m, b, c] }
    )

    // ---------------- replicate consensus ----------------
    ch_peaks_grouped = MACS3_CALLPEAK.out.peaks
        .map { m, p -> [m.id, m, p] }
        .join(MACS3_CALLPEAK.out.relaxed.map { m, r -> [m.id, r] })
        .flatMap { id, m, p, r ->
            (groupsOf[id] ?: []).collect { k -> [groupKey(k, groups[k].samples.size()), [m.replicate.toString(), p, r]] }
        }
        .groupTuple()
        .map { k, items ->
            def s = items.sort { a, b -> a[0] <=> b[0] }   // stable order -> stable task hashes for -resume
            def key = k.toString()
            [key, groups[key], s.collect { it2 -> it2[1] }, s.collect { it2 -> it2[2] }]
        }
        .branch { key, info, filtered, relaxed ->
            narrow: info.peak_type == 'narrow'
            broad: true
        }
    IDR_CONSENSUS(ch_peaks_grouped.narrow.map { key, info, filtered, relaxed -> [key, info, relaxed, filtered] })
    BROAD_CONSENSUS(ch_peaks_grouped.broad.map { key, info, filtered, relaxed -> [key, info, filtered] })
    ch_consensus = IDR_CONSENSUS.out.consensus.mix(BROAD_CONSENSUS.out.consensus)

    // per-sample replicable peaks (>= consensus_min_reps replicates of the same target/condition) -> DiffBind input
    REPLICABLE_PEAKS(
        MACS3_CALLPEAK.out.peaks
            .flatMap { m, pk ->
                (groupsOf[m.id] ?: []).findAll { k -> groups[k].condition != 'all' }
                    .collect { k -> [groupKey(k, groups[k].samples.size()), [m.id, pk]] }
            }
            .groupTuple()
            .map { k, items ->
                def s = items.sort { a, b -> a[0] <=> b[0] }
                [k.toString(), s.collect { r -> r[0] }, s.collect { r -> r[1] }]
            }
    )

    // ---------------- signal matrices ----------------
    ch_bw_sorted = BAMCOVERAGE.out.bigwig
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .map { lst -> [lst.collect { r -> r[0].id }, lst.collect { r -> r[1] }] }
    COMPUTEMATRIX_TSS(ch_bw_sorted, MAKE_TXDB.out.tss)

    ch_bw_by_id = BAMCOVERAGE.out.bigwig.map { m, b -> [m.id, b] }
    ch_group_bw = ch_consensus
        .flatMap { key, info, c -> info.samples.collect { id -> [id, groupKey(key, info.samples.size())] } }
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
    ch_bam_sorted = ch_bam
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .map { lst -> [lst.collect { r -> r[0].id }, lst.collect { r -> r[1] }, lst.collect { r -> r[2] }] }
    DEEPTOOLS_QC(ch_bam_sorted)

    SAMPLE_STATS(
        SAMTOOLS_FILTER.out.fragments.map { m, f -> [m.id, m, f] }
            .join(BOWTIE2_ALIGN.out.log.map { m, l -> [m.id, l] })
            .join(PICARD_MARKDUP.out.metrics.map { m, d -> [m.id, d] })
            .join(MACS3_CALLPEAK.out.peaks.map { m, p -> [m.id, p] }, remainder: true)
            .join(SEACR.out.peaks.map { m, p -> [m.id, p] }, remainder: true)
            .join(ch_sf)
            .map { id, m, f, l, d, p, s, n, sf -> [m, f, l, d, p ?: [], s ?: [], n, sf ?: 'NA'] }
    )

    MULTIQC(
        FASTQC.out.zip.flatten()
            .mix(TRIMGALORE.out.report.flatten())
            .mix(BOWTIE2_ALIGN.out.log.map { m, l -> l })
            .mix(PICARD_MARKDUP.out.metrics.map { m, d -> d })
            .collect()
    )

    // ---------------- figures -> plot/plots_DDMMYY.pdf ----------------
    PLOT_QC(
        SAMPLE_STATS.out.csv.collect(),
        SAMTOOLS_FILTER.out.fraglen.map { m, f -> f }.collect(),
        PRESEQ.out.curve.map { m, c -> c }.collect(),
        DEEPTOOLS_QC.out.fingerprint,
        DEEPTOOLS_QC.out.counts,
        MACS3_CALLPEAK.out.peaks.mix(SEACR.out.peaks).map { m, p -> p }.collect().ifEmpty([])
    )
    PLOT_SIGNAL(
        COMPUTEMATRIX_TSS.out.matrix,
        COMPUTEMATRIX_PEAKS.out.matrix.map { k, mtx -> mtx }.collect().ifEmpty([])
    )
    COLLECT_PLOTS(
        PLOT_QC.out.rds.mix(PLOT_SIGNAL.out.rds).collect().map { r -> tuple('', r) },
        date,
        'CUT&Tag processing'
    )
}
