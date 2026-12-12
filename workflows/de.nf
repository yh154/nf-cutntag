// --module de: standalone differential binding. Reads only published outputs of a previous `--module process` run.

include { deInputSets }                                       from '../utils/de_design'
include { MAKE_TXDB }                                         from '../modules/local/consensus'
include { DIFFBIND; ANNOTATE_DE; HOMER_DE; COMPUTEMATRIX_DE } from '../modules/local/diffbind'
include { COLLECT_PLOTS; APPEND_PLOTS; PLOT_DE_SIGNAL }       from '../modules/local/plots'

workflow DE {
    take:
    date

    main:
    // one set per contrasts file: [name, sheet, contrasts, files, summits, heatmap spec, bigwigs]
    ch_sets = channel.fromList(deInputSets())
    DIFFBIND(ch_sets.map { s -> s[0..4] })
    COMPUTEMATRIX_DE(DIFFBIND.out.contrast_dirs.join(ch_sets.map { s -> [s[0], s[5], s[6]] }))
    PLOT_DE_SIGNAL(COMPUTEMATRIX_DE.out.matrices)
    MAKE_TXDB(file(params.gtf))
    ANNOTATE_DE(DIFFBIND.out.sites.join(DIFFBIND.out.results).join(DIFFBIND.out.sample_info), MAKE_TXDB.out.txdb, MAKE_TXDB.out.genes)

    // HOMER known motifs, separately for the up and the down sites of each contrast (background: all DiffBind sites)
    if (params.fasta) {
        HOMER_DE(
            DIFFBIND.out.de_beds
                .flatMap { name, beds ->
                    (beds instanceof List ? beds : [beds])
                        .findAll { b -> b.countLines() >= (params.homer_min_sites as int) }
                        .collect { b -> [name, b.parent.name, b.baseName, b] }
                }
                .combine(DIFFBIND.out.sites, by: 0),
            file(params.fasta)
        )
    } else {
        log.warn 'No --fasta given: HOMER motif analysis of up/down sites skipped'
    }

    COLLECT_PLOTS(
        DIFFBIND.out.overview_rds.mix(ANNOTATE_DE.out.rds.transpose(), DIFFBIND.out.contrast_rds, PLOT_DE_SIGNAL.out.rds).groupTuple(),
        date,
        'CUT&Tag differential binding'
    )
    // append to the process run's PDF (the newest <outdir>/plots_*.pdf; plot/plots_*.pdf from older runs), replacing
    // it under the same name in <outdir>. DE parts of earlier runs with other contrasts files stay in it, re-run
    // contrasts files are replaced. Without a process PDF, the PDF holds the DE plots only.
    def processPdf = (files("${params.outdir}/plots_*.pdf") + files("${params.outdir}/plot/plots_*.pdf")).max { f -> f.lastModified() }
    if (!processPdf) {
        log.warn "No plots_*.pdf from a process run in ${params.outdir}: plots_${date}.pdf holds only the DE plots"
    }
    APPEND_PLOTS(
        processPdf ?: [],
        COLLECT_PLOTS.out.pdf.collect(),
        processPdf ? processPdf.name : "plots_${date}.pdf"
    )
}
