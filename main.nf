#!/usr/bin/env nextflow
/*
 * CUT&Tag pipeline for transcription factors and histone marks.
 *   --module process : FASTQ -> BAM, tracks, peaks, consensus + replicable peaks, QC, plots
 *   --module de      : standalone DiffBind analysis on any subset of processed samples
 */

include { validateParams } from './subworkflows/local/utils'
include { PROCESS }        from './workflows/process'
include { DIFFBIND_WF }    from './workflows/diffbind'

workflow {
    validateParams()
    def date = new Date().format('ddMMyy')
    if (params.module == 'process') {
        PROCESS(date)
    } else {
        DIFFBIND_WF(date)
    }
}
