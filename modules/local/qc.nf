// QC data (tables only; all figures are drawn later with ggplot2) and the MultiQC report.

process SAMPLE_STATS {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(fragments), path(bt2log), path(dupmetrics), path(macs3), path(seacr), val(spike), val(sf)

    output:
    path "${meta.id}.stats.csv", emit: csv

    script:
    def peak_block = macs3 ? """
    n_macs3=\$(wc -l < ${macs3} | tr -d ' ')
    n_seacr=\$(wc -l < ${seacr} | tr -d ' ')
    in_macs3=0; in_seacr=0
    if [ \$n_macs3 -gt 0 ]; then in_macs3=\$(bedtools intersect -u -a ${fragments} -b ${macs3} | wc -l | tr -d ' '); fi
    if [ \$n_seacr -gt 0 ]; then in_seacr=\$(bedtools intersect -u -a ${fragments} -b ${seacr} | wc -l | tr -d ' '); fi
    """ : 'n_macs3=NA; n_seacr=NA; in_macs3=NA; in_seacr=NA'
    """
    total=\$(awk '/reads; of these/ {print \$1; exit}' ${bt2log})
    align=\$(awk '/overall alignment rate/ {sub("%", "", \$1); print \$1; exit}' ${bt2log})
    dup=\$(awk -F '\\t' '/^## METRICS CLASS/ {getline; for (i = 1; i <= NF; i++) if (\$i == "PERCENT_DUPLICATION") c = i; getline; print \$c; exit}' ${dupmetrics})
    frags=\$(zcat ${fragments} | wc -l | tr -d ' ')
    ${peak_block}
    awk -v OFS=',' -v id=${meta.id} -v tg=${meta.target} -v tt=${meta.target_type} -v pt=${meta.peak_type ?: 'NA'} \\
        -v cond=${meta.condition} -v rep=${meta.replicate} \\
        -v total=\$total -v align=\$align -v dup=\$dup -v frags=\$frags \\
        -v nm=\$n_macs3 -v ns=\$n_seacr -v im=\$in_macs3 -v is=\$in_seacr -v spike=${spike} -v sf=${sf} 'BEGIN {
        fm = (im == "NA" || frags == 0) ? "NA" : im / frags
        fs = (is == "NA" || frags == 0) ? "NA" : is / frags
        sfr = (spike == "NA") ? "NA" : spike / (spike + frags)
        print "sample", "target", "target_type", "peak_type", "condition", "replicate", "total_pairs", "alignment_rate_pct", "duplication_rate", "filtered_fragments", "macs3_peaks", "seacr_peaks", "frip_macs3", "frip_seacr", "spikein_fragments", "spikein_fraction", "scale_factor"
        print id, tg, tt, pt, cond, rep, total, align, dup, frags, nm, ns, fm, fs, spike, sfr, sf
    }' > ${meta.id}.stats.csv
    """

    stub:
    """
    touch ${meta.id}.stats.csv
    """
}

process DEEPTOOLS_QC {
    label 'process_medium'

    input:
    tuple val(labels), path(bams), path(bais)

    output:
    path "multibam_counts.tab", emit: counts
    path "fingerprint.tab",     emit: fingerprint

    script:
    """
    multiBamSummary bins -b ${bams} -l ${labels.join(' ')} --binSize 5000 -p ${task.cpus} \\
        -o multibam.npz --outRawCounts multibam_counts.tab
    plotFingerprint -b ${bams} -l ${labels.join(' ')} -p ${task.cpus} --skipZeros \\
        --outRawCounts fingerprint.tab -plot fingerprint_unused.png
    """

    stub:
    """
    touch multibam_counts.tab fingerprint.tab
    """
}

process COMPUTEMATRIX_TSS {
    label 'process_medium'

    input:
    tuple val(labels), path(bigwigs)
    path tss

    output:
    path "tss_matrix.gz", emit: matrix

    script:
    """
    computeMatrix reference-point --referencePoint TSS -R ${tss} -S ${bigwigs} \\
        --samplesLabel ${labels.join(' ')} -b ${params.tss_window} -a ${params.tss_window} \\
        --binSize 100 --missingDataAsZero -p ${task.cpus} -o tss_matrix.gz
    """

    stub:
    """
    echo | gzip > tss_matrix.gz
    """
}

process COMPUTEMATRIX_PEAKS {
    tag "${key}"
    label 'process_medium'

    input:
    tuple val(key), val(info), path(consensus), val(labels), path(bigwigs)

    output:
    tuple val(key), path("${key}.peak_matrix.gz"), emit: matrix

    script:
    // centre: summit for narrow consensus, midpoint for broad
    def centre = info.peak_type == 'narrow' ?
        "awk -v OFS='\\t' '{s = \$2 + \$10; print \$1, s, s + 1}'" :
        "awk -v OFS='\\t' '{m = int((\$2 + \$3) / 2); print \$1, m, m + 1}'"
    """
    ${centre} ${consensus} > centres.bed
    if [ -s centres.bed ]; then
        computeMatrix reference-point --referencePoint center -R centres.bed -S ${bigwigs} \\
            --samplesLabel ${labels.join(' ')} -b ${params.tss_window} -a ${params.tss_window} \\
            --binSize 100 --missingDataAsZero -p ${task.cpus} -o ${key}.peak_matrix.gz
    else
        echo | gzip > ${key}.peak_matrix.gz
    fi
    """

    stub:
    """
    echo | gzip > ${key}.peak_matrix.gz
    """
}

process MULTIQC {
    label 'process_single'
    publishDir "${params.outdir}/qc", mode: params.publish_dir_mode

    input:
    path files, stageAs: 'inputs/*'

    output:
    path "multiqc_report.html", emit: report

    script:
    """
    multiqc inputs -n multiqc_report.html --no-data-dir -f --cl-config "show_analysis_paths: false" --cl-config "show_analysis_time: false"
    """

    stub:
    """
    touch multiqc_report.html
    """
}
