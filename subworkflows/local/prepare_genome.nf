// Genome (and optional spike-in) bowtie2 indexes, given or built from FASTA, plus the TxDb from the GTF.

include { BOWTIE2_BUILD }                          from '../../modules/local/reads'
include { BOWTIE2_BUILD as BOWTIE2_BUILD_SPIKEIN } from '../../modules/local/reads'
include { MAKE_TXDB }                              from '../../modules/local/consensus'
include { bowtie2Index; spikeinEnabled }           from '../../utils/params'

workflow PREPARE_GENOME {
    main:
    // all paths were checked in validateParams()
    if (params.bowtie2_index) {
        ch_index = channel.value(bowtie2Index(params.bowtie2_index.toString()))
    } else {
        ch_index = BOWTIE2_BUILD(file(params.fasta)).index
    }

    // an index wins over a fasta; empty when spike-in is off
    ch_spikein_index = channel.empty()
    if (spikeinEnabled()) {
        if (params.spikein_bowtie2_index) {
            ch_spikein_index = channel.value(bowtie2Index(params.spikein_bowtie2_index.toString()))
        } else {
            ch_spikein_index = BOWTIE2_BUILD_SPIKEIN(file(params.spikein_fasta)).index
        }
    }

    MAKE_TXDB(file(params.gtf))

    emit:
    index         = ch_index
    spikein_index = ch_spikein_index
    tss           = MAKE_TXDB.out.tss
}
