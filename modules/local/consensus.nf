// Replicate consensus peak sets, per-sample replicable peaks (DiffBind input) and the TxDb used for annotation.

process IDR_CONSENSUS {
    tag "${key}"
    label 'process_low'
    publishDir "${params.outdir}/consensus", mode: params.publish_dir_mode

    input:
    tuple val(key), val(info), path(relaxed, stageAs: 'relaxed/*'), path(filtered, stageAs: 'filtered/*')

    output:
    tuple val(key), val(info), path("${key}.replicate_consensus.bed"), emit: consensus

    script:
    def r = relaxed instanceof List ? relaxed : [relaxed]
    def f = filtered instanceof List ? filtered : [filtered]
    def cmd
    if (r.size() == 1) {
        // single replicate: its q-filtered peaks, IDR columns NA
        cmd = "awk -v OFS='\\t' '{print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10,\"NA\",\"NA\"}' ${f[0]} > ${key}.replicate_consensus.bed"
    } else {
        // all replicate pairs; keep the pair with the most reproducible peaks (ENCODE "optimal" set)
        def idx = (0..<r.size()).toList()
        def pairs = idx.collectMany { i -> idx.findAll { j -> j > i }.collect { j -> [i, j] } }.collect { ij ->
            "idr --samples ${r[ij[0]]} ${r[ij[1]]} --input-file-type narrowPeak --rank p.value " +
            "--idr-threshold ${params.idr_threshold} --output-file pair_${ij[0]}_${ij[1]}.idr 2> pair_${ij[0]}_${ij[1]}.log"
        }
        cmd = pairs.join('\n') + """
        best=\$(wc -l pair_*.idr | grep -v ' total\$' | sort -k1,1nr | head -n 1 | awk '{print \$2}')
        cut -f 1-12 \$best | sort -k1,1 -k2,2n > ${key}.replicate_consensus.bed
        """
    }
    """
    ${cmd}
    """

    stub:
    """
    touch ${key}.replicate_consensus.bed
    """
}

process BROAD_CONSENSUS {
    tag "${key}"
    label 'process_single'
    publishDir "${params.outdir}/consensus", mode: params.publish_dir_mode

    input:
    tuple val(key), val(info), path(peaks, stageAs: 'peaks/*')

    output:
    tuple val(key), val(info), path("${key}.replicate_consensus.bed"), emit: consensus

    script:
    def p = peaks instanceof List ? peaks : [peaks]
    def min_reps = Math.min(params.consensus_min_reps as int, p.size())
    def sorted = p.withIndex().collect { pk, i -> "cut -f 1-3 ${pk} | sort -k1,1 -k2,2n > s_${i}.bed" }.join('\n')
    def files = (0..<p.size()).collect { i -> "s_${i}.bed" }.join(' ')
    def merge = p.size() == 1 ?
        "awk -v OFS='\\t' '{print \$1, \$2, \$3, 1}' s_0.bed > ${key}.replicate_consensus.bed" :
        "bedtools multiinter -i ${files} | awk -v OFS='\\t' -v m=${min_reps} '\$4 >= m {print \$1, \$2, \$3, \$4}' " +
        "| bedtools merge -i stdin -c 4 -o max > ${key}.replicate_consensus.bed"
    """
    ${sorted}
    ${merge}
    """

    stub:
    """
    touch ${key}.replicate_consensus.bed
    """
}

// Per-sample replicable peaks: a sample's peak is kept only if it overlaps a peak of at least
// (min_reps - 1) other replicates of the same target/condition. Rows and columns are those of the
// MACS3 file (narrowPeak 10 columns incl. summit, broadPeak 9 columns), so DiffBind reads them unchanged.
process REPLICABLE_PEAKS {
    tag "${key}"
    label 'process_single'
    publishDir "${params.outdir}/peaks/replicable", mode: params.publish_dir_mode

    input:
    tuple val(key), val(ids), path(peaks, stageAs: 'peaks/*')

    output:
    path "*_replicable_peaks.*Peak", emit: peaks

    script:
    def p = peaks instanceof List ? peaks : [peaks]
    def min_reps = Math.min(params.consensus_min_reps as int, p.size())
    def cmds = (0..<p.size()).collect { i ->
        def a = p[i]
        def ext = a.name.tokenize('.').last()
        def others = (0..<p.size()).findAll { j -> j != i }
        def hits = others.collect { j ->
            "bedtools intersect -a ${a} -b ${p[j]} -c | awk '{print (\$NF > 0 ? 1 : 0)}' > hit_${i}_${j}.txt"
        }.join('\n')
        def paste = others ? "paste ${a} " + others.collect { j -> "hit_${i}_${j}.txt" }.join(' ') : "cat ${a}"
        """
        ${hits}
        ${paste} | awk -F'\\t' -v OFS='\\t' -v k=${others.size()} -v m=${min_reps} '{s = 1; for (c = NF - k + 1; c <= NF && k > 0; c++) s += \$c; if (s >= m) {line = \$1; for (c = 2; c <= NF - k; c++) line = line OFS \$c; print line}}' > ${ids[i]}_replicable_peaks.${ext}
        """.stripIndent()
    }.join('\n')
    """
    ${cmds}
    """

    stub:
    def ids_l = ids instanceof List ? ids : [ids]
    def p = peaks instanceof List ? peaks : [peaks]
    """
    ${(0..<p.size()).collect { i -> "touch ${ids_l[i]}_replicable_peaks.${p[i].name.tokenize('.').last()}" }.join('\n')}
    """
}

process MAKE_TXDB {
    tag "${gtf.name}"
    label 'process_low'

    input:
    path gtf

    output:
    path "txdb.sqlite",   emit: txdb
    path "genes.csv",     emit: genes
    path "genes_tss.bed", emit: tss

    script:
    """
    make_txdb.R ${gtf}
    """

    stub:
    """
    touch txdb.sqlite genes.csv genes_tss.bed
    """
}
