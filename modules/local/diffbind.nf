// Standalone differential-binding module (DiffBind). Counting and normalisation happen once;
// every contrast is analysed on the same DBA object.

process DIFFBIND {
    tag "${name}"
    label 'process_medium'
    // published layout: de/<name>/{dba_object.rds,normalized_counts.csv,<contrast>/{up,down}.bed}
    publishDir path: { "${params.outdir}/de/${name}" }, mode: params.publish_dir_mode,
        saveAs: { f -> f.startsWith('overall/') ? f.substring(8) : f.startsWith('contrasts/') ? f.substring(10) : null }

    input:
    tuple val(name), val(sheet_txt), val(contrasts_txt), path(files, stageAs: 'data/*'), val(summits)   // summits: 'FALSE' or an integer, as text

    output:
    tuple val(name), path("diffbind_sites.bed"), emit: sites
    tuple val(name), path("{site_sample_info,contrast_samples}.csv"), emit: sample_info   // both files go to ANNOTATE_DE (identified there by file name)
    tuple val(name), path("results/*.csv"),      emit: results
    path "overall/*"
    tuple val(name), path("contrasts/*/*.bed"),  emit: de_beds
    tuple val(name), path("01_overview.rds"),    emit: overview_rds
    tuple val(name), path("03_contrasts.rds"),   emit: contrast_rds
    tuple val(name), path("contrasts"),          emit: contrast_dirs

    script:
    """
    cat > diffbind_sheet.csv <<'EOF_SHEET'
${sheet_txt}EOF_SHEET
    cat > contrasts.csv <<'EOF_CONTRASTS'
${contrasts_txt}EOF_CONTRASTS
    diffbind.R --sheet diffbind_sheet.csv --contrasts contrasts.csv --data data --cores ${task.cpus} \\
        --min-overlap ${params.de_min_overlap} --summits ${summits} \\
        --normalize ${params.de_normalize} --method ${params.de_method} --fit-type ${params.de_fit_type} \\
        --block-batch ${params.de_block_batch} --spikein ${params.de_spikein} \\
        --fdr ${params.de_fdr} --lfc ${params.de_lfc}
    """

    stub:
    """
    mkdir -p overall results contrasts/stub
    touch diffbind_sites.bed site_sample_info.csv contrast_samples.csv results/stub.csv overall/normalized_counts.csv overall/dba_object.rds
    touch contrasts/stub/up.bed contrasts/stub/down.bed 01_overview.rds 03_contrasts.rds
    """
}

process ANNOTATE_DE {
    tag "${name}"
    label 'process_low'
    // only the per-contrast tables are published (de/<name>/<contrast>/all_tested_sites_annotated.csv)
    publishDir path: { "${params.outdir}/de/${name}" }, mode: params.publish_dir_mode,
        saveAs: { f -> f.startsWith('contrasts/') ? f.substring(10) : null }

    input:
    tuple val(name), path(consensus), path(results, stageAs: 'results/*'), path(sample_files)   // site_sample_info.csv, contrast_samples.csv
    path txdb
    path genes

    output:
    path "overall/diffbind_sites_annotated.csv"
    path "contrasts/*/all_tested_sites_annotated.csv"
    tuple val(name), path("{02_annotation,03b_contrast_annotation}.rds"), emit: rds

    script:
    """
    annotate_de.R ${consensus} results ${txdb} ${genes} ${params.promoter_upstream} ${params.promoter_downstream} ${params.de_fdr} ${params.de_lfc} ${sample_files}
    """

    stub:
    """
    mkdir -p overall contrasts/stub
    touch overall/diffbind_sites_annotated.csv contrasts/stub/all_tested_sites_annotated.csv 02_annotation.rds 03b_contrast_annotation.rds
    """
}

// HOMER known motifs for one direction (up | down) of one contrast; background = all DiffBind sites.
process HOMER_DE {
    tag "${name}:${contrast}:${direction}"
    label 'process_medium'
    publishDir path: { "${params.outdir}/de/${name}/${contrast}" }, mode: params.publish_dir_mode

    input:
    tuple val(name), val(contrast), val(direction), path(sites_of_interest), path(background)
    path fasta

    output:
    tuple val(name), val(contrast), path("${direction}_knownResults.txt"),                        emit: known
    tuple val(name), val(contrast), path("${direction}_homerMotifs.all.motifs"), optional: true, emit: denovo

    script:
    def denovo = params.homer_denovo ? '' : '-nomotif'
    """
    awk -v OFS='\\t' '{print \$1, \$2, \$3, \$4, ".", "+"}' ${sites_of_interest} > fg.bed
    awk -v OFS='\\t' '{print \$1, \$2, \$3, \$4, ".", "+"}' ${background} > bg.bed
    findMotifsGenome.pl fg.bed ${fasta} homer_out -size ${params.homer_size} -bg bg.bed -p ${task.cpus} ${denovo} -preparsedDir preparsed
    # HOMER exits 0 even when its binaries fail; a working run always lists the whole motif library
    [ \$(wc -l < homer_out/knownResults.txt) -gt 10 ] || { echo "HOMER produced no known-motif results" >&2; exit 1; }
    cp homer_out/knownResults.txt ${direction}_knownResults.txt
    if [ -f homer_out/homerMotifs.all.motifs ]; then cp homer_out/homerMotifs.all.motifs ${direction}_homerMotifs.all.motifs; fi
    """

    stub:
    """
    touch ${direction}_knownResults.txt
    """
}

// Signal around differential-site summits (centre of each DiffBind site = the summit when re-centred,
// the midpoint otherwise). One computeMatrix per contrast, up and down sites as two groups.
process COMPUTEMATRIX_DE {
    tag "${name}"
    label 'process_medium'

    input:
    tuple val(name), path(contrasts, stageAs: 'contrasts'), val(spec), path(bigwigs)   // spec: lines "contrast<TAB>sample1,sample2"

    output:
    tuple val(name), path("matrices/*.matrix.gz"), emit: matrices

    script:
    """
    mkdir -p matrices
    cat > spec.tsv <<'EOF_SPEC'
${spec}EOF_SPEC
    while IFS=\$'\\t' read -r c samples; do
        regions=""
        mkdir -p centres/\$c
        for d in up down; do
            f=contrasts/\$c/\$d.bed
            if [ -s \$f ]; then
                awk -v OFS='\\t' '{m = int((\$2 + \$3) / 2); print \$1, m, m + 1, \$4}' \$f > centres/\$c/\$d.bed
                regions="\$regions centres/\$c/\$d.bed"
            fi
        done
        [ -z "\$regions" ] && continue
        bws=\$(for s in \$(echo \$samples | tr ',' ' '); do ls \${s}_[0-9]*bp_*.bw; done | tr '\\n' ' ')
        computeMatrix reference-point --referencePoint center -R \$regions -S \$bws \\
            --samplesLabel \$(echo \$samples | tr ',' ' ') \\
            -b ${params.de_signal_window} -a ${params.de_signal_window} --binSize 50 --missingDataAsZero \\
            -p ${task.cpus} -o matrices/\$c.matrix.gz
    done < spec.tsv
    """

    stub:
    """
    mkdir -p matrices
    echo | gzip > matrices/stub.matrix.gz
    """
}
