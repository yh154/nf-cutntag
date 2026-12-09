// BAM-level steps. Only the final filtered BAMs are published.

process SPIKEIN_FILTER {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/bam", mode: params.publish_dir_mode, pattern: '*.spikein.bam*'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.spikein.bam"), path("${meta.id}.spikein.bam.bai"), emit: bam
    tuple val(meta), env('NFRAG'),                                                        emit: count

    script:
    """
    samtools view -@ ${task.cpus} -b -q ${params.min_mapq} -f 2 -F 2308 -o ${meta.id}.spikein.bam ${bam}
    samtools index ${meta.id}.spikein.bam
    NFRAG=\$(samtools view -c -f 0x40 ${meta.id}.spikein.bam)
    """

    stub:
    """
    touch ${meta.id}.spikein.bam ${meta.id}.spikein.bam.bai
    NFRAG=5000
    """
}

process PICARD_MARKDUP {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.markdup.bam"),          emit: bam
    tuple val(meta), path("${meta.id}.markdup_metrics.txt"), emit: metrics

    script:
    def xmx = Math.max(1024, ((task.memory.toMega() * 0.9) as int))
    """
    picard -Xmx${xmx}m MarkDuplicates \\
        -I ${bam} -O ${meta.id}.markdup.bam -M ${meta.id}.markdup_metrics.txt \\
        --VALIDATION_STRINGENCY LENIENT --TMP_DIR . --ASSUME_SORT_ORDER coordinate
    """

    stub:
    """
    touch ${meta.id}.markdup.bam ${meta.id}.markdup_metrics.txt
    """
}

/*
 * One pass from the marked BAM to the analysis BAM:
 * MAPQ, proper pairs, primary only, optional duplicate removal (by target_type),
 * canonical chromosomes, blacklist, and removal of mates left orphaned by any filter.
 * Also writes the fragment BED (read1 of each pair, intermediate) and the fragment-length table.
 */
process SAMTOOLS_FILTER {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/bam", mode: params.publish_dir_mode, pattern: '*.{bam,bam.bai}'

    input:
    tuple val(meta), path(bam)
    path chrom_sizes
    path blacklist

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.fragments.bed.gz"),                emit: fragments
    tuple val(meta), path("${meta.id}.fraglen.csv"),                     emit: fraglen

    script:
    def dedup = (meta.target_type == 'TF' && params.dedup_tf) ||
                (meta.target_type == 'histone' && params.dedup_histone) ||
                (meta.target_type == 'control' && params.dedup_control)
    def flags = dedup ? 3332 : 2308     // 0x904 (+0x400 duplicates)
    def bl = blacklist ? "samtools view -L ${blacklist} step1.bam | cut -f 1" : 'true'
    """
    awk -v OFS='\\t' -v re='${params.keep_chroms_regex}' '\$1 ~ re {print \$1, 0, \$2}' ${chrom_sizes} > keep.bed
    samtools index -@ ${task.cpus} ${bam}
    samtools view -@ ${task.cpus} -b -q ${params.min_mapq} -f 2 -F ${flags} -L keep.bed -o step1.bam ${bam}
    samtools index step1.bam

    # read names to drop: blacklist overlaps + mates orphaned by MAPQ/duplicate filters
    { ${bl}; samtools view step1.bam | cut -f 1 | LC_ALL=C sort | uniq -u; } | LC_ALL=C sort -u > exclude.txt
    if [ -s exclude.txt ]; then
        samtools view -@ ${task.cpus} -b -N ^exclude.txt -o ${meta.id}.bam step1.bam
    else
        mv step1.bam ${meta.id}.bam
    fi
    samtools index -@ ${task.cpus} ${meta.id}.bam
    rm -f step1.bam step1.bam.bai

    # fragments from read1 of each proper pair (leftmost coordinate from mate when read1 is reverse)
    samtools view -f 0x42 ${meta.id}.bam \\
      | awk -v OFS='\\t' '{t=\$9; if (t<0) {t=-t; s=\$8-1} else {s=\$4-1}; if (t>0) print \$3, s, s+t}' \\
      | gzip -1 > ${meta.id}.fragments.bed.gz
    zcat ${meta.id}.fragments.bed.gz \\
      | awk -v id=${meta.id} '{c[\$3-\$2]++} END {print "sample,length,count"; for (l in c) print id "," l "," c[l]}' \\
      > ${meta.id}.fraglen.csv
    """

    stub:
    """
    touch ${meta.id}.bam ${meta.id}.bam.bai
    echo | gzip > ${meta.id}.fragments.bed.gz
    echo "sample,length,count" > ${meta.id}.fraglen.csv
    """
}

process PRESEQ {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.preseq.txt"), emit: curve

    script:
    """
    preseq lc_extrap -B -P -seg_len 1000000 -o ${meta.id}.preseq.txt ${bam} \\
      || printf "TOTAL_READS\\tEXPECTED_DISTINCT\\tLOWER_0.95CI\\tUPPER_0.95CI\\n" > ${meta.id}.preseq.txt
    """

    stub:
    """
    printf "TOTAL_READS\\tEXPECTED_DISTINCT\\tLOWER_0.95CI\\tUPPER_0.95CI\\n" > ${meta.id}.preseq.txt
    """
}
