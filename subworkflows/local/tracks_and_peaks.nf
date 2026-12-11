// Scaled bigWig and bedGraph tracks, then per-sample peaks (MACS3 + SEACR; settings from meta.peak_type, IgG from meta.control).

include { BAMCOVERAGE; BEDGRAPH; MACS3_CALLPEAK; SEACR } from '../../modules/local/signal'

workflow TRACKS_AND_PEAKS {
    take:
    bam          // [meta, bam, bai]
    fragments    // [meta, fragments]
    scale        // [id, spike_fragments, scale_factor]
    chrom_sizes

    main:
    BAMCOVERAGE(
        bam.map { m, b, i -> [m.id, m, b, i] }.join(scale).map { _id, m, b, i, _n, sf -> [m, b, i, sf] }
    )
    BEDGRAPH(
        fragments.map { m, f -> [m.id, m, f] }.join(scale).map { _id, m, f, _n, sf -> [m, f, sf] },
        chrom_sizes
    )

    // each treated sample is paired with its control's file, or [] when it has none
    def none = channel.of(['__none__', []])
    ch_frag_ctrl = fragments.map { m, f -> [m.id, f] }.mix(none)
    MACS3_CALLPEAK(
        fragments
            .filter { m, _f -> m.target_type != 'control' }
            .map { m, f -> [m.control ?: '__none__', m, f] }
            .combine(ch_frag_ctrl, by: 0)
            .map { _k, m, f, c -> [m, f, c] },
        params.gsize
    )
    ch_bg_ctrl = BEDGRAPH.out.bedgraph.map { m, b -> [m.id, b] }.mix(none)
    SEACR(
        BEDGRAPH.out.bedgraph
            .filter { m, _b -> m.target_type != 'control' }
            .map { m, b -> [m.control ?: '__none__', m, b] }
            .combine(ch_bg_ctrl, by: 0)
            .map { _k, m, b, c -> [m, b, c] }
    )

    emit:
    bigwig        = BAMCOVERAGE.out.bigwig        // [meta, bw]
    macs3_peaks   = MACS3_CALLPEAK.out.peaks      // [meta, peaks]
    macs3_relaxed = MACS3_CALLPEAK.out.relaxed    // [meta, relaxed peaks] (IDR input)
    seacr_peaks   = SEACR.out.peaks               // [meta, peaks]
}
