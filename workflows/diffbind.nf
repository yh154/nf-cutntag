// Standalone differential-binding module. Reads only published outputs of a previous `--module process` run.

include { readSamplesheet; readCsv; refPath } from '../subworkflows/local/utils'
include { MAKE_TXDB }                         from '../modules/local/consensus'
include { DIFFBIND; ANNOTATE_DE; HOMER_DE; COMPUTEMATRIX_DE } from '../modules/local/diffbind'
include { COLLECT_PLOTS; PLOT_DE_SIGNAL }                   from '../modules/local/plots'

workflow DIFFBIND_WF {
    take:
    date

    main:
    def metaById = readSamplesheet(params.input, false).collectEntries { s -> [(s[0].id): s[0]] }
    def rd = file(params.outdir, checkIfExists: true)   // the process run's output directory; DE results go to <outdir>/de
    def bwOf = { id -> def l = file("${rd}/bigwig/${id}_*bp_*.bw"); l ? l[0] : rd.resolve("bigwig/${id}_*bp_*.bw") }   // names carry _<bin>bp_<norm>
    def errs = []

    // ---- spike-in counts (read once) ----
    def spikeCounts = [:]
    def summary = rd.resolve('qc/summary.csv')
    if (params.de_spikein) {
        if (!summary.exists()) {
            errs << "--de_spikein needs ${summary} from a process run with --spikein_genome"
        } else {
            readCsv(summary).each { r -> spikeCounts[r.sample] = r.spikein_fragments }
        }
    }

    // ---- --contrasts: file, comma list or glob; each file is one independent DiffBind run ----
    def cfiles = params.contrasts.toString().split(',').collectMany { p -> files(p.trim(), checkIfExists: true) }.findAll { f -> f.exists() }.unique { f -> f.toString() }.sort { f -> f.toString() }
    if (!cfiles) {
        error("--contrasts ${params.contrasts} matches no file")
    }
    def stems = cfiles.collect { f -> f.baseName }
    stems.findAll { n -> stems.count(n) > 1 }.unique().each { n -> errs << "two contrasts files are named '${n}'; their output folders would collide" }
    if ('pipeline_info' in stems) {
        errs << "a contrasts file cannot be named 'pipeline_info'"
    }

    def sets = []
    cfiles.each { cf ->
        def errs0 = errs.size()
        def pfx = "${cf.name}: ".toString()
        // ---- contrasts file: contrast,factor,numerator,denominator[,target]; "numerator vs denominator" ----
        def rawContrasts = readCsv(cf.toString())
        if (!rawContrasts) {
            errs << (pfx + 'file is empty')
            return
        }
        def missing = ['contrast', 'factor', 'numerator', 'denominator'].findAll { c -> !rawContrasts[0].containsKey(c) }
        if (missing) {
            errs << (pfx + "missing column(s) ${missing.join(', ')}")
            return
        }
        def contrasts = rawContrasts.collect { c ->
            [contrast : c.contrast,
             factor   : c.factor,
             numerator: c.numerator,
             reference: c.denominator,
             target   : c.target ?: '']
        }
        def cnames = contrasts.collect { c -> c.contrast }
        cnames.findAll { n -> cnames.count(n) > 1 }.unique().each { n -> errs << (pfx + "duplicated contrast name '${n}'") }
        cnames.findAll { n -> !(n ==~ /[A-Za-z0-9._-]+/) }.each { n -> errs << (pfx + "contrast name '${n}': use only letters, digits, '.', '_' and '-'") }
        def contrastsTxt = (['contrast,factor,numerator,reference'] +
            contrasts.collect { c -> [c.contrast, c.factor, c.numerator, c.reference].join(',') }).join('\n') + '\n'

        def treated = metaById.values().findAll { m -> m.target_type != 'control' }
        def tcol = contrasts.collect { c -> c.target }.unique()
        def targets
        if (tcol == ['']) {
            targets = treated.collect { m -> m.target }.unique()      // no target column: samples.csv must hold one target
            if (targets.size() != 1) {
                errs << (pfx + "needs a 'target' column: ${params.input} has several targets (${targets.join(', ')})")
            }
        } else if ('' in tcol) {
            errs << (pfx + "'target' must be filled in for every row (or the column left out)")
        } else {
            targets = tcol
            if (targets.size() > 1) {
                errs << (pfx + "mixes targets (${targets.join(', ')}); DiffBind runs one target at a time, use one contrasts file per target")
            }
        }
        if (errs.size() > errs0) {
            return
        }
        def tsamples = treated.findAll { m -> m.target == targets[0] }
        if (!tsamples) {
            errs << (pfx + "no non-control samples with target '${targets[0]}' in ${params.input}")
            return
        }
        // samples = target's samples whose condition is used by a condition contrast (all of them if only batch contrasts)
        def condUsed = contrasts.findAll { c -> c.factor == 'condition' }.collectMany { c -> [c.numerator, c.reference] }.unique()
        def selected = condUsed ? tsamples.findAll { m -> m.condition in condUsed } : tsamples
        log.info "DE ${cf.baseName}: ${selected.size()} samples, target ${targets[0]}: ${selected.collect { m -> m.id }.join(', ')}"

        def rows = selected.collect { m ->
            def ext = m.peak_type == 'broad' ? 'broadPeak' : 'narrowPeak'
            def r = [
                sample   : m.id,
                target   : m.target,
                condition: m.condition,
                replicate: m.replicate,
                batch    : m.batch ?: 'none',
                peak_type: m.peak_type,
                bam      : rd.resolve("bam/${m.id}.bam"),
                bai      : rd.resolve("bam/${m.id}.bam.bai"),
                peaks    : rd.resolve("peaks/replicable/${m.id}_replicable_peaks.${ext}"),
                control  : m.control,
                cbam     : m.control ? rd.resolve("bam/${m.control}.bam") : null,
                cbai     : m.control ? rd.resolve("bam/${m.control}.bam.bai") : null,
            ]
            def needed = [r.bam, r.bai, r.peaks, bwOf(m.id)] + (m.control ? [r.cbam, r.cbai] : [])
            needed.findAll { f -> !f.exists() }.each { f -> errs << (pfx + "${m.id}: missing processed file ${f}") }
            return r
        }
        if (params.de_spikein && summary.exists()) {
            rows.each { r ->
                def n = spikeCounts[r.sample]
                if (!n || n == 'NA' || !(n ==~ /[0-9.eE+]+/) || (n as double) <= 0) {
                    errs << (pfx + "${r.sample}: no spike-in fragment count in ${summary} (was the process run made with --spikein_genome?)")
                }
            }
        }

        def conds = tsamples.collect { m -> m.condition }.unique()
        def batches = rows.collect { r -> r.batch }.unique()
        contrasts.each { c ->
            if (!(c.factor in ['condition', 'batch'])) {
                errs << (pfx + "contrast ${c.contrast}: factor must be condition or batch")
            }
            def levels = c.factor == 'batch' ? batches : conds
            [c.numerator, c.reference].each { lv ->
                if (!(lv in levels)) {
                    errs << (pfx + "contrast ${c.contrast}: level '${lv}' not found for ${c.factor} among ${targets[0]} samples")
                }
            }
        }
        if (params.de_block_batch && batches.size() < 2) {
            errs << (pfx + "--de_block_batch needs at least two batches (a 'batch' column in ${params.input})")
        }

        // ---- DiffBind sample sheet (file names as staged under data/) ----
        def header = 'SampleID,Factor,Condition,Treatment,Replicate,bamReads,ControlID,bamControl,Peaks,PeakCaller,SpikeinReads'
        def lines = rows.collect { r ->
            [r.sample, r.target, r.condition, r.batch, r.replicate, "data/${r.bam.name}",
             r.control ?: '', r.cbam ? "data/${r.cbam.name}" : '',
             "data/${r.peaks.name}", r.peak_type == 'broad' ? 'bed' : 'narrow',
             params.de_spikein ? spikeCounts[r.sample] : ''].join(',')
        }
        def sheetTxt = ([header] + lines).join('\n') + '\n'
        def files = rows.collectMany { r ->
            [r.bam, r.bai, r.peaks] + (r.cbam ? [r.cbam, r.cbai] : [])
        }.unique { f -> f.toString() }

        // DiffBind re-centres on summits (±N bp) once for the whole set: narrow peaks 200 by default, broad domains none
        def ptypes = rows.collect { r -> r.peak_type }.unique()
        // false (any case) -> R's FALSE, which must be upper-case; 0 is a different setting and stays 0
        def sOpt = params.de_summits == null ? null : params.de_summits.toString().trim().toUpperCase()
        if (sOpt != null && sOpt != 'FALSE' && !(sOpt ==~ /[0-9]+/)) {
            error("--de_summits must be false or a non-negative integer, got '${params.de_summits}'")
        }
        def summits = sOpt == null ? (ptypes == ['narrow'] ? '200' : 'FALSE') : sOpt
        if (sOpt == null && ptypes.size() > 1) {
            log.warn "DE ${cf.baseName}: samples mix narrow and broad peaks; DiffBind counts them with one setting, so no summit re-centring (summits = FALSE). Set --de_summits to override"
        }
        log.info "DE ${cf.baseName}: DiffBind summits ${summits}"
        // contrast -> samples shown in its signal heatmap (the two compared levels), ordered by condition
        def colOf = [condition: 'condition', batch: 'batch']
        def specTxt = contrasts.collect { c ->
            def inC = rows.findAll { r -> r[colOf[c.factor]] in [c.numerator, c.reference] }.sort { a, b -> (a[colOf[c.factor]] <=> b[colOf[c.factor]]) ?: (a.sample <=> b.sample) }
            "${c.contrast}\t${inC.collect { r -> r.sample }.join(',')}".toString()
        }.join('\n') + '\n'
        def bws = rows.collect { r -> bwOf(r.sample) }
        sets << [cf.baseName, sheetTxt, contrastsTxt, files, summits, specTxt, bws]
    }
    if (errs) {
        error('DE input problems:\n  - ' + errs.join('\n  - '))
    }

    ch_sets = channel.fromList(sets)
    DIFFBIND(ch_sets.map { s -> s[0..4] })
    COMPUTEMATRIX_DE(DIFFBIND.out.contrast_dirs.join(ch_sets.map { s -> [s[0], s[5], s[6]] }))
    PLOT_DE_SIGNAL(COMPUTEMATRIX_DE.out.matrices)
    MAKE_TXDB(file(refPath('gtf'), checkIfExists: true))
    ANNOTATE_DE(DIFFBIND.out.sites.join(DIFFBIND.out.results).join(DIFFBIND.out.sample_info), MAKE_TXDB.out.txdb, MAKE_TXDB.out.genes)

    // HOMER known motifs, separately for the up and the down sites of each contrast (background: all DiffBind sites)
    if (refPath('fasta')) {
        HOMER_DE(
            DIFFBIND.out.de_beds
                .flatMap { name, beds ->
                    (beds instanceof List ? beds : [beds])
                        .findAll { b -> b.countLines() >= (params.homer_min_sites as int) }
                        .collect { b -> [name, b.parent.name, b.baseName, b] }
                }
                .combine(DIFFBIND.out.sites, by: 0),
            file(refPath('fasta'), checkIfExists: true)
        )
    } else {
        log.warn 'No --fasta given: HOMER motif analysis of up/down sites skipped'
    }

    COLLECT_PLOTS(
        DIFFBIND.out.overview_rds.mix(ANNOTATE_DE.out.rds.transpose(), DIFFBIND.out.contrast_rds, PLOT_DE_SIGNAL.out.rds).groupTuple(),
        date,
        'CUT&Tag differential binding'
    )
}
