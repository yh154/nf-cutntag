#!/usr/bin/env nextflow
/*
 * CUT&Tag pipeline for transcription factors and histone marks.
 *   --module process : FASTQ -> BAM, tracks, peaks, consensus + replicable peaks, QC, plots
 *   --module de      : standalone DiffBind analysis on any subset of processed samples
 */

include { validateParams } from './utils/params'
include { PROCESS }        from './workflows/process'
include { DE }             from './workflows/de'

workflow {
    validateParams()
    def date = new Date().format('ddMMyy')
    if (params.module == 'process') {
        PROCESS(date)
    } else {
        DE(date)
    }
}
