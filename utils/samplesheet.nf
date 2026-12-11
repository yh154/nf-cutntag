// Samplesheet parsing and replicate grouping (plain functions).

def readCsv(path) {
    def f = file(path, checkIfExists: true)
    return f.splitCsv(header: true, strip: true, quote: '"').collect { row ->
        row.collectEntries { k, v -> [(k.trim()): (v == null ? '' : v.toString().trim())] }
    }
}

// FASTQ paths: absolute paths and URLs are used as given; relative paths (or bare file names)
// are resolved against --fastq_dir when set, otherwise against the samplesheet's directory.
def resolveFastq(String fq, baseDir) {
    if (!fq || fq.startsWith('/') || fq ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/) {
        return fq
    }
    return baseDir.resolve(fq).toString()
}

// Returns [[meta, [fastq_1, fastq_2]], ...]
def readSamplesheet(path, boolean checkFastq) {
    def fqDir = params.fastq_dir ? file(params.fastq_dir).toAbsolutePath() : file(path).toAbsolutePath().parent
    def rows = readCsv(path)
    rows.each { r ->
        r.fastq_1 = resolveFastq(r.fastq_1, fqDir)
        r.fastq_2 = resolveFastq(r.fastq_2, fqDir)
    }
    def required = ['sample', 'condition', 'replicate', 'target', 'target_type', 'peak_type', 'control', 'fastq_1', 'fastq_2']
    def errs = []
    if (!rows) {
        error("samples sheet ${path} is empty")
    }
    def missingCols = required.findAll { c -> !rows[0].containsKey(c) }
    if (missingCols) {
        error("samples sheet ${path} is missing columns: ${missingCols.join(', ')}")
    }
    def ids = rows.collect { r -> r.sample }
    def dupIds = ids.findAll { i -> ids.count(i) > 1 }.unique()
    if (dupIds) {
        errs << "duplicated sample names: ${dupIds.join(', ')}"
    }
    def byId = rows.collectEntries { r -> [(r.sample): r] }
    rows.each { r ->
        def id = r.sample
        if (!(id ==~ /[A-Za-z0-9._-]+/)) {
            errs << "${id}: sample names may only contain letters, digits, '.', '_' and '-'"
        }
        if (!(r.target_type in ['TF', 'histone', 'control'])) {
            errs << "${id}: target_type must be TF, histone or control"
        }
        if (r.target_type != 'control' && !(r.peak_type in ['narrow', 'broad'])) {
            errs << "${id}: peak_type must be narrow or broad"
        }
        if (r.control) {
            if (!byId.containsKey(r.control)) {
                errs << "${id}: control '${r.control}' is not a sample in the sheet"
            } else if (byId[r.control].target_type != 'control') {
                errs << "${id}: control '${r.control}' must have target_type control"
            }
        }
        if (checkFastq) {
            [r.fastq_1, r.fastq_2].each { fq ->
                if (!fq || !file(fq).exists()) {
                    errs << "${id}: FASTQ not found: '${fq}'"
                }
            }
        }
    }
    rows.findAll { r -> r.target_type != 'control' }
        .groupBy { r -> "${r.target}_${r.condition}" }
        .each { g, rs ->
            def types = rs.collect { r -> r.peak_type }.unique()
            if (types.size() > 1) {
                errs << "replicates of ${g} mix peak types (${types.join(', ')})"
            }
            def reps = rs.collect { r -> r.replicate }
            if (reps.unique(false).size() != reps.size()) {
                errs << "replicate numbers repeat within ${g}"
            }
        }
    if (errs) {
        error("samples sheet ${path}:\n  - " + errs.join('\n  - '))
    }
    return rows.collect { r ->
        def meta = [
            id         : r.sample,
            condition  : r.condition,
            replicate  : r.replicate,
            target     : r.target,
            target_type: r.target_type,
            peak_type  : r.target_type == 'control' ? '' : r.peak_type,
            control    : r.control ?: ''
        ]
        [meta, checkFastq ? [file(r.fastq_1), file(r.fastq_2)] : []]
    }
}

// Consensus groups: <target>_<condition>, plus <target>_all when a target spans >1 condition.
def consensusGroups(samples) {
    def info = [:]
    def treated = samples.collect { s -> s[0] }.findAll { m -> m.target_type != 'control' }
    treated.groupBy { m -> m.target }.each { target, ms ->
        def conds = ms.collect { m -> m.condition }.unique()
        def sets = conds.collect { c -> ["${target}_${c}".toString(), ms.findAll { m -> m.condition == c }, c] }
        if (conds.size() > 1) {
            sets << ["${target}_all".toString(), ms, 'all']
        }
        sets.each { s ->
            def key = s[0]
            def members = s[1]
            info[key] = [
                key        : key,
                target     : target,
                condition  : s[2],
                target_type: members[0].target_type,
                peak_type  : members[0].peak_type,
                samples    : members.collect { m -> m.id }.sort()
            ]
        }
    }
    return info
}
