// Reads -> filtered BAM: FastQC, trimming, bowtie2, duplicate marking, library complexity, MAPQ/chromosome/blacklist filter.

include { FASTQC; TRIMGALORE; BOWTIE2_ALIGN }             from '../../modules/local/reads'
include { PICARD_MARKDUP; SAMTOOLS_FILTER; PRESEQ }       from '../../modules/local/bam'

workflow ALIGN_READS {
    take:
    reads        // [meta, [fastq_1, fastq_2]]
    index        // [folder, name]
    chrom_sizes
    blacklist    // file or []

    main:
    FASTQC(reads)
    TRIMGALORE(reads)
    BOWTIE2_ALIGN(TRIMGALORE.out.reads, index, '')
    PICARD_MARKDUP(BOWTIE2_ALIGN.out.bam)
    PRESEQ(BOWTIE2_ALIGN.out.bam)
    SAMTOOLS_FILTER(PICARD_MARKDUP.out.bam, chrom_sizes, blacklist)

    emit:
    trimmed     = TRIMGALORE.out.reads
    bam         = SAMTOOLS_FILTER.out.bam         // [meta, bam, bai]
    fragments   = SAMTOOLS_FILTER.out.fragments   // [meta, fragments]
    fraglen     = SAMTOOLS_FILTER.out.fraglen
    align_log   = BOWTIE2_ALIGN.out.log
    dup_metrics = PICARD_MARKDUP.out.metrics
    preseq      = PRESEQ.out.curve
    fastqc_zip  = FASTQC.out.zip
    trim_report = TRIMGALORE.out.report
}
