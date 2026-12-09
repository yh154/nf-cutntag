// ggplot2 figures. Each PLOT_* task writes a list of ggplot objects (<NN>_<section>.rds, work dir only);
// COLLECT_PLOTS prints them all, in section order, into the single published PDF.

process PLOT_QC {
    label 'process_low'
    publishDir "${params.outdir}/qc", mode: params.publish_dir_mode, pattern: 'summary.csv'

    input:
    path stats,       stageAs: 'stats/*'
    path fraglen,     stageAs: 'fraglen/*'
    path preseq,      stageAs: 'preseq/*'
    path fingerprint
    path multibam
    path peaks,       stageAs: 'peaks/*'

    output:
    path "01_qc.rds",   emit: rds
    path "summary.csv", emit: summary

    script:
    """
    plot_qc.R stats fraglen preseq ${fingerprint} ${multibam} peaks
    """

    stub:
    """
    touch 01_qc.rds summary.csv
    """
}

process PLOT_SIGNAL {
    label 'process_low'

    input:
    path tss_matrix
    path peak_matrices, stageAs: 'peaks/*'

    output:
    path "02_signal.rds", emit: rds

    script:
    """
    plot_signal.R ${tss_matrix} peaks
    """

    stub:
    """
    touch 02_signal.rds
    """
}

process COLLECT_PLOTS {
    label 'process_low'
    publishDir path: { "${params.outdir}${params.module == 'de' ? "/de/${name}" : ''}/plot" }, mode: params.publish_dir_mode

    input:
    tuple val(name), path(rds, stageAs: 'rds/*')
    val date
    val title

    output:
    path "plots_${date}.pdf", emit: pdf

    script:
    """
    collect_plots.R rds plots_${date}.pdf "${title}${name ? ': ' + name : ''}"
    """

    stub:
    """
    touch plots_${date}.pdf
    """
}

process PLOT_DE_SIGNAL {
    tag "${name}"
    label 'process_low'

    input:
    tuple val(name), path(matrices, stageAs: 'matrices/*')

    output:
    tuple val(name), path("04_de_signal.rds"), emit: rds

    script:
    """
    plot_de_signal.R matrices
    """

    stub:
    """
    touch 04_de_signal.rds
    """
}
