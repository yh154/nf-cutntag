// ggplot2 figures. Each PLOT_* task writes a list of ggplot objects (<NN>_<section>.rds, work dir only);
// COLLECT_PLOTS prints them, in section order, into one PDF; in a DE run APPEND_PLOTS adds those to the process PDF.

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

// Process run: <outdir>/plots_DDMMYY.pdf. DE run: one de_<contrasts file>.pdf per set, for APPEND_PLOTS.
process COLLECT_PLOTS {
    tag "${name ?: 'process'}"
    label 'process_low'
    publishDir "${params.outdir}", mode: params.publish_dir_mode, enabled: params.module == 'process'

    input:
    tuple val(name), path(rds, stageAs: 'rds/*')
    val date
    val title

    output:
    path "${name ? 'de_' + name : 'plots_' + date}.pdf", emit: pdf

    script:
    """
    collect_plots.R rds ${name ? 'de_' + name : 'plots_' + date}.pdf "${title}${name ? ': ' + name : ''}"
    """

    stub:
    """
    touch ${name ? 'de_' + name : 'plots_' + date}.pdf
    """
}

// DE run: the process run's PDF (if any) + this run's DE PDFs -> one PDF, published under the process PDF's name
// so it replaces it. DE parts already in that PDF from earlier runs with other contrasts files are kept; parts of
// the contrasts files re-run now are replaced (see append_plots.sh).
process APPEND_PLOTS {
    label 'process_low'
    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
    path existing_pdf, stageAs: 'existing/*'
    path de_pdfs,      stageAs: 'de/*'
    val out_name

    output:
    path out_name, emit: pdf

    script:
    def existing = existing_pdf ? "${existing_pdf}" : ''     // staged path, already 'existing/<name>'
    """
    append_plots.sh ${out_name} "${existing}" de/*.pdf
    """

    stub:
    """
    touch ${out_name}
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
