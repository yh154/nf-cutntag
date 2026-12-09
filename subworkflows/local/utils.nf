// Parameter validation and samplesheet parsing (plain Groovy; no plugins needed offline).

def refPath(String key) {
    def direct = [
        bowtie2    : params.bowtie2_index,
        fasta      : params.fasta,
        chrom_sizes: params.chrom_sizes,
        blacklist  : params.blacklist,
        gtf        : params.gtf,
        gsize      : params.gsize
    ][key]
    if (direct) {
        return direct
    }
    if (params.genome) {
        def g = params.genomes[params.genome]
        if (!g) {
            error("Genome '${params.genome}' is not defined in params.genomes")
        }
        return g[key]
    }
    return null
}

def spikeinRef(String key) {
    if (key == 'bowtie2' && params.spikein_bowtie2_index) {
        return params.spikein_bowtie2_index
    }
    if (!params.spikein_genome) {
        return null
    }
    def g = params.genomes[params.spikein_genome]
    if (!g) {
        error("Spike-in genome '${params.spikein_genome}' is not defined in params.genomes")
    }
    return g[key]
}

def spikeinEnabled() {
    return (params.spikein_genome || params.spikein_bowtie2_index) as boolean
}

def validateParams() {
    def errs = []
    if (!(params.module in ['process', 'de'])) {
        errs << "--module must be 'process' or 'de' (got '${params.module}')"
    }
    if (!(params.publish_dir_mode in ['copy', 'link'])) {
        errs << "--publish_dir_mode must be 'copy' or 'link' (symlinks are not allowed; got '${params.publish_dir_mode}')"
    }
    if (!params.input) {
        errs << '--input samples.csv is required'
    }
    if (params.module == 'process') {
        if (!refPath('bowtie2') && !refPath('fasta')) {
            errs << 'a bowtie2 index (--bowtie2_index or genomes.<g>.bowtie2) or --fasta is required'
        }
        if (!refPath('chrom_sizes')) {
            errs << '--chrom_sizes (or genomes.<g>.chrom_sizes) is required'
        }
        if (!refPath('gtf')) {
            errs << '--gtf (or genomes.<g>.gtf) is required'
        }
        if (!refPath('gsize')) {
            errs << '--gsize (or genomes.<g>.gsize) is required'
        }
        if (spikeinEnabled() && !spikeinRef('bowtie2') && !spikeinRef('fasta')) {
            errs << "spike-in genome '${params.spikein_genome}' needs genomes.<g>.bowtie2 or .fasta"
        }
    }
    if (params.module == 'de') {
        ['contrasts'].each { k ->
            if (!params[k]) {
                errs << "--${k} is required for --module de"
            }
        }
        if (!refPath('gtf')) {
            errs << '--gtf (or genomes.<g>.gtf) is required'
        }
        if (!(params.de_normalize in ['lib', 'RLE', 'TMM'])) {
            errs << "--de_normalize must be lib, RLE or TMM"
        }
        if (!(params.de_fit_type in ['local', 'parametric', 'mean'])) {
            errs << "--de_fit_type must be local, parametric or mean"
        }
        if (!(params.de_method in ['deseq2', 'edger'])) {
            errs << "--de_method must be deseq2 or edger"
        }
    }
    if (errs) {
        error('Invalid parameters:\n  - ' + errs.join('\n  - '))
    }
}

def readCsv(path) {
    def f = file(path, checkIfExists: true)
    return f.splitCsv(header: true, strip: true, quote: '"').collect { row ->
        row.collectEntries { k, v -> [(k.trim()): (v == null ? '' : v.toString().trim())] }
    }
}

// FASTQ paths may be absolute, URLs, or relative to the samplesheet's directory.
def resolveFastq(String fq, sheetDir) {
    if (!fq || fq.startsWith('/') || fq ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/) {
        return fq
    }
    return sheetDir.resolve(fq).toString()
}

// Returns [[meta, [fastq_1, fastq_2]], ...]
def readSamplesheet(path, boolean checkFastq) {
    def sheetDir = file(path).toAbsolutePath().parent
    def rows = readCsv(path)
    rows.each { r ->
        r.fastq_1 = resolveFastq(r.fastq_1, sheetDir)
        r.fastq_2 = resolveFastq(r.fastq_2, sheetDir)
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
