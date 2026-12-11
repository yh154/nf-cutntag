// Parameter checks and reference helpers (plain functions; no plugins needed offline).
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

