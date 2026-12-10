// Coverage tracks and per-sample peak calling. Peak settings come from meta.peak_type (per sample).

process BAMCOVERAGE {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/bigwig", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(bam), path(bai), val(sf)

    output:
    tuple val(meta), path("${meta.id}_*bp_*.bw"), emit: bigwig

    script:
    // one track per sample: spike-in scaled when a scale factor exists, otherwise fragments per million.
    // The BAM holds proper pairs only, so fragments = mapped reads / 2 and scale = 1e6 / fragments = 2e6 / reads
    // (bamCoverage's own CPM would divide by both mates and come out half as large).
    def bin = 1
    def nm  = sf ? 'spikein' : 'cpm'
    def getsf = sf ? "SF=${sf}" : """SF=\$(python -c "import pysam; print('%.10g' % (2e6 / sum(int(l.split()[2]) for l in pysam.idxstats('${bam}').splitlines())))")"""
    """
    ${getsf}
    bamCoverage -b ${bam} -o ${meta.id}_${bin}bp_${nm}.bw --binSize ${bin} --extendReads \\
        -p ${task.cpus} --normalizeUsing None --scaleFactor \$SF
    """

    stub:
    """
    touch ${meta.id}_1bp_${sf ? 'spikein' : 'cpm'}.bw
    """
}

// Fragment pile-up for SEACR (intermediate). TF fragment-length filter and spike-in scaling applied here.
process BEDGRAPH {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(fragments), val(sf)
    path chrom_sizes

    output:
    tuple val(meta), path("${meta.id}.fragments.bg"), emit: bedgraph

    script:
    def maxlen = (meta.target_type == 'TF' && params.tf_fragment_max > 0) ? params.tf_fragment_max : 0
    def scale = sf ?: 1
    """
    zcat ${fragments} \\
      | awk -v m=${maxlen} -v OFS='\\t' 'm == 0 || \$3 - \$2 <= m' \\
      | sort -k1,1 -k2,2n \\
      | bedtools genomecov -bg -i stdin -g ${chrom_sizes} \\
      | awk -v s=${scale} -v OFS='\\t' '{print \$1, \$2, \$3, \$4 * s}' > ${meta.id}.fragments.bg
    """

    stub:
    """
    touch ${meta.id}.fragments.bg
    """
}

process MACS3_CALLPEAK {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/peaks/macs3", mode: params.publish_dir_mode,
        pattern: '*_{peaks.narrowPeak,peaks.broadPeak,summits.bed}'

    input:
    tuple val(meta), path(fragments), path(control)
    val gsize

    output:
    tuple val(meta), path("${meta.id}_peaks.{narrowPeak,broadPeak}"),                emit: peaks
    tuple val(meta), path("${meta.id}_relaxed.*Peak"),                emit: relaxed
    tuple val(meta), path("${meta.id}_summits.bed"), optional: true, emit: summits

    script:
    def maxlen = (meta.target_type == 'TF' && params.tf_fragment_max > 0) ? params.tf_fragment_max : 0
    def ctrl = control ? "-c ${control}" : ''
    def broad = meta.peak_type == 'broad'
    def args = broad ? params.macs3_broad_args : params.macs3_narrow_args
    def min_q = -Math.log10(params.macs3_qvalue as double)
    def post = broad ? "cp ${meta.id}_peaks.broadPeak ${meta.id}_relaxed.broadPeak" : """
    # relaxed set (feeds IDR) -> kept in work dir only; published set filtered on q-value
    mv ${meta.id}_peaks.narrowPeak ${meta.id}_relaxed.narrowPeak
    awk -v t=${min_q} '\$9 >= t' ${meta.id}_relaxed.narrowPeak > ${meta.id}_peaks.narrowPeak
    awk 'NR == FNR {keep[\$4]; next} (\$4 in keep)' ${meta.id}_peaks.narrowPeak ${meta.id}_summits.bed > summits.tmp
    mv summits.tmp ${meta.id}_summits.bed
    """
    """
    zcat ${fragments} | awk -v m=${maxlen} 'm == 0 || \$3 - \$2 <= m' > treat.bedpe
    macs3 callpeak -t treat.bedpe ${ctrl} -f BEDPE -g ${gsize} -n ${meta.id} --outdir . ${args}
    ${post}
    rm -f treat.bedpe ${meta.id}_peaks.gappedPeak ${meta.id}_peaks.xls ${meta.id}_model.r
    """

    stub:
    def ext = meta.peak_type == 'broad' ? 'broadPeak' : 'narrowPeak'
    """
    touch ${meta.id}_peaks.${ext}
    touch ${meta.id}_relaxed.${ext}
    if [ "${ext}" = narrowPeak ]; then touch ${meta.id}_summits.bed; fi
    """
}

process SEACR {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/peaks/seacr", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(bedgraph), path(control)

    output:
    tuple val(meta), path("${meta.id}_seacr.bed"), emit: peaks

    script:
    def broad = meta.peak_type == 'broad'
    def mode = broad ? params.seacr_broad_mode : params.seacr_narrow_mode
    def top = broad ? params.seacr_top_broad : params.seacr_top_narrow
    def ctrl = control ? "${control} norm" : "${top} non"
    """
    SEACR_1.3.sh ${bedgraph} ${ctrl} ${mode} ${meta.id}
    if [ -f ${meta.id}.${mode}.bed ]; then mv ${meta.id}.${mode}.bed ${meta.id}_seacr.bed; else touch ${meta.id}_seacr.bed; fi
    """

    stub:
    """
    touch ${meta.id}_seacr.bed
    """
}
