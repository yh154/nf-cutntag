// Read-level steps: QC, trimming, index build, alignment.

process FASTQC {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(reads)

    output:
    path "*_fastqc.zip", emit: zip

    script:
    """
    fastqc -t ${task.cpus} -q ${reads}
    """

    stub:
    """
    touch ${meta.id}_1_fastqc.zip ${meta.id}_2_fastqc.zip
    """
}

process TRIMGALORE {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_val_{1,2}.fq.gz"), emit: reads
    path "*_trimming_report.txt",                       emit: report

    script:
    // trim_galore --cores N uses roughly 3N+3 threads
    def cores = Math.max(1, ((task.cpus as int) - 3).intdiv(3) + 1)
    """
    trim_galore --paired --nextera --length 20 --gzip --cores ${cores} \\
        --basename ${meta.id} ${reads[0]} ${reads[1]}
    """

    stub:
    """
    echo | gzip > ${meta.id}_val_1.fq.gz; echo | gzip > ${meta.id}_val_2.fq.gz
    touch ${meta.id}_R1_trimming_report.txt
    """
}

// Only runs when no index was given. The index is not published: it stays in work/ (reused with -resume).
process BOWTIE2_BUILD {
    tag "${fasta.baseName}"
    label 'process_medium'

    input:
    path fasta

    output:
    tuple path("bowtie2"), val("${fasta.baseName}"), emit: index

    script:
    """
    mkdir bowtie2
    bowtie2-build --threads ${task.cpus} ${fasta} bowtie2/${fasta.baseName}
    """

    stub:
    """
    mkdir bowtie2; touch bowtie2/${fasta.baseName}.1.bt2 bowtie2/${fasta.baseName}.rev.1.bt2
    """
}

// Shell snippet setting INDEX to the bowtie2 index prefix. With no prefix the folder must hold exactly one index.
def findIndex(index, prefix) {
    if (prefix) {
        return """INDEX=${index}/${prefix}
    ls \${INDEX}.rev.1.bt2* >/dev/null 2>&1 || { echo "No bowtie2 index ${prefix} in ${index}" >&2; exit 1; }"""
    }
    return """N=\$(ls ${index}/*.rev.1.bt2* 2>/dev/null | wc -l)
    [ "\$N" -eq 1 ] || { echo "Expected one bowtie2 index in ${index}, found \$N; give the index prefix (e.g. ${index}/hg38)" >&2; exit 1; }
    F=\$(ls ${index}/*.rev.1.bt2*)
    INDEX=\${F%.rev.1.bt2*}"""
}

// Primary-genome alignment. BOWTIE2_SPIKEIN below is the same command against the spike-in genome.
process BOWTIE2_ALIGN {
    tag "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(reads)
    tuple path(index), val(prefix)   // prefix '' = the only index in the folder
    val extra_args

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), emit: bam
    tuple val(meta), path("${meta.id}.bowtie2.log"), emit: log

    script:
    def sort_threads = Math.max(1, (task.cpus as int).intdiv(4))
    def align_threads = Math.max(1, (task.cpus as int) - sort_threads)
    def sort_mem = Math.max(256, ((task.memory.toMega() * 0.5 / sort_threads) as int))
    """
    ${findIndex(index, prefix)}

    bowtie2 -p ${align_threads} --local --very-sensitive --no-mixed --no-discordant \\
        --phred33 -I 10 -X 700 ${extra_args} --rg-id ${meta.id} --rg SM:${meta.id} --rg PL:ILLUMINA \\
        -x \$INDEX -1 ${reads[0]} -2 ${reads[1]} 2> ${meta.id}.bowtie2.log \\
      | samtools view -u - \\
      | samtools sort -@ ${sort_threads} -m ${sort_mem}M -T tmp_sort -o ${meta.id}.sorted.bam -
    """

    stub:
    """
    touch ${meta.id}.sorted.bam ${meta.id}.bowtie2.log
    """
}

process BOWTIE2_SPIKEIN {
    tag "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(reads)
    tuple path(index), val(prefix)   // prefix '' = the only index in the folder
    val extra_args

    output:
    tuple val(meta), path("${meta.id}.spikein.sorted.bam"), emit: bam

    script:
    def sort_threads = Math.max(1, (task.cpus as int).intdiv(4))
    def align_threads = Math.max(1, (task.cpus as int) - sort_threads)
    """
    ${findIndex(index, prefix)}

    bowtie2 -p ${align_threads} --local --very-sensitive --no-mixed --no-discordant \\
        --phred33 -I 10 -X 700 ${extra_args} --rg-id ${meta.id} --rg SM:${meta.id} --rg PL:ILLUMINA \\
        -x \$INDEX -1 ${reads[0]} -2 ${reads[1]} 2> ${meta.id}.spikein.bowtie2.log \\
      | samtools view -u - \\
      | samtools sort -@ ${sort_threads} -T tmp_sort -o ${meta.id}.spikein.sorted.bam -
    """

    stub:
    """
    touch ${meta.id}.spikein.sorted.bam
    """
}
