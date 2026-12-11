// Per-sample scaling: [id, spike_fragments | 'NA', scale_factor | 0]. Without spike-in every sample gets 'NA'/0 (CPM).

include { BOWTIE2_SPIKEIN } from '../../modules/local/reads'
include { SPIKEIN_FILTER }  from '../../modules/local/bam'
include { spikeinEnabled }  from '../../utils/params'

workflow SPIKEIN_SCALING {
    take:
    trimmed         // [meta, [r1, r2]]
    spikein_index   // [folder, name]; empty when spike-in is off

    main:
    if (spikeinEnabled()) {
        BOWTIE2_SPIKEIN(trimmed, spikein_index, '--no-overlap --no-dovetail')
        SPIKEIN_FILTER(BOWTIE2_SPIKEIN.out.bam)
        ch_scale = SPIKEIN_FILTER.out.count
            .map { m, n -> [m.id, n as long] }
            .toList()
            .flatMap { lst ->
                def low = lst.findAll { r -> r[1] < (params.spikein_min_reads as long) }
                if (low) {
                    error("Too few spike-in fragments (< ${params.spikein_min_reads}) for: " +
                          low.collect { r -> "${r[0]} (${r[1]})" }.join(', ') +
                          '. Rerun without spike-in (--spikein_fasta / --spikein_bowtie2_index) or lower --spikein_min_reads.')
                }
                lst.collect { r -> [r[0], r[1], (params.spikein_constant as double) / r[1]] }
            }
    } else {
        ch_scale = trimmed.map { m, _r -> [m.id, 'NA', 0] }
    }

    emit:
    scale = ch_scale
}
