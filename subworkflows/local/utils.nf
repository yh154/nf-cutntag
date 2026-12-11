// Parameter validation and samplesheet parsing (plain Groovy; no plugins needed offline).

// References are plain params (--fasta, --gtf, ...), set on the command line or in a -c config;
// the command line wins. validateParams() checks every given path exists before anything runs.

// A bowtie2 index given as a folder (holding one index) or as a prefix (folder/name) -> [folder, name or '']
def bowtie2Index(String p) {
    def f = file(p)
    if (f.isDirectory()) {
        return [f, '']
    }
    return [f.parent, f.name]
}

// null when p is a usable bowtie2 index (a folder holding one index, or a prefix), else the reason
def bowtie2IndexError(String p) {
    def f = file(p)
    def found = f.isDirectory() ? files("${f}/*.rev.1.bt2*") : (f.parent?.isDirectory() ? files("${p}.rev.1.bt2*") : [])
    if (!found) {
        return "no bowtie2 index at '${p}' (give a folder holding one index, or an index prefix folder/name)"
    }
    if (f.isDirectory() && found.size() > 1) {
        return "'${p}' holds ${found.size()} bowtie2 indexes; give the prefix of one (folder/name)"
    }
    return null
}

def spikeinEnabled() {
    return (params.spikein_bowtie2_index || params.spikein_fasta) as boolean
}

// required: the param must be set; either way, a set path must exist
def checkFile(errs, String name, boolean required) {
    def v = params[name]
    if (!v) {
        if (required) {
            errs << "--${name} is required"
        }
    } else if (!file(v.toString()).exists()) {
        errs << "--${name} file not found: ${v}"
    }
}

def validateParams() {
    def errs = []
    if (!(params.module in ['process', 'de'])) {
        errs << "--module must be 'process' or 'de' (got '${params.module}')"
    }
    if (!(params.publish_dir_mode in ['copy', 'link'])) {
        errs << "--publish_dir_mode must be 'copy' or 'link' (symlinks are not allowed; got '${params.publish_dir_mode}')"
    }
    checkFile(errs, 'input', true)
    if (params.module == 'process') {
        if (params.fastq_dir && !file(params.fastq_dir).isDirectory()) {
            errs << "--fastq_dir ${params.fastq_dir} is not a directory"
        }
        // genome: a bowtie2 index, or a fasta to build one from
        if (params.bowtie2_index) {
            def e = bowtie2IndexError(params.bowtie2_index.toString())
            if (e) {
                errs << "--bowtie2_index: ${e}"
            }
        } else if (!params.fasta) {
            errs << '--bowtie2_index or --fasta is required'
        }
        checkFile(errs, 'fasta', false)
        checkFile(errs, 'chrom_sizes', true)
        checkFile(errs, 'gtf', true)
        checkFile(errs, 'blacklist', false)
        if (!params.gsize) {
            errs << '--gsize is required'
        } else if (!(params.gsize.toString() ==~ /[0-9]+(\.[0-9]+)?([eE][0-9]+)?|hs|mm|ce|dm/)) {
            errs << "--gsize must be an effective genome size (a number, or MACS3's hs/mm/ce/dm), got '${params.gsize}'"
        }
        // spike-in (optional): an index wins over a fasta
        if (params.spikein_bowtie2_index) {
            def e = bowtie2IndexError(params.spikein_bowtie2_index.toString())
            if (e) {
                errs << "--spikein_bowtie2_index: ${e}"
            }
        } else {
            checkFile(errs, 'spikein_fasta', false)
        }
    }
    if (params.module == 'de') {
        if (!params.contrasts) {
            errs << '--contrasts is required for --module de'
        }
        checkFile(errs, 'gtf', true)
        checkFile(errs, 'fasta', false)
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
