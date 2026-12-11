# nf-cutntag — CUT&Tag pipeline (TFs + histone marks)

Nextflow DSL2. Two modules:

* `--module process` (default): FASTQ → filtered BAM → bigWig, per-sample peaks (MACS3 + SEACR), replicate consensus, QC, one PDF of ggplot2 figures.
* `--module de`: standalone DiffBind analysis of processed samples; `contrasts.csv` defines the comparisons and selects the samples.

## Quick start

```bash
# local test (Docker)
python3 assets/test/make_test_data.py                        # once: writes assets/test/data/ (not kept in git)
nextflow run main.nf -profile test,docker -resume
nextflow run main.nf -profile test,docker -resume --module de       # reads results/, writes results/de/
nextflow run main.nf -profile test,docker -resume --module de --de_block_batch   # same, batch as a blocking factor
nextflow run main.nf -profile test,docker -resume --spikein_fasta assets/test/data/ecoli.fa --outdir results_spikein

# cluster (Slurm + Apptainer): cluster settings and the reference each in their own -c config
nextflow run main.nf -profile slurm,apptainer -c examples/cluster.config -c examples/hg38.config -resume \
    --input samples.csv --outdir results [--spikein_fasta ecoli.fa]
nextflow run main.nf -profile slurm,apptainer -c examples/cluster.config -c examples/hg38.config -resume \
    --module de --input samples.csv --contrasts 'contrasts_*.csv' \
    --outdir results [--de_method deseq2|edger] [--de_spikein] [--de_block_batch]
```

On a cluster, pull the images once, one at a time, before the first run. Parallel pulls into a shared Apptainer cache can fail with `not found in layout`:
```bash
export APPTAINER_CACHEDIR=/path/to/scratch/apptainer_cache/.layers   # keep it out of a small home quota
assets/pull_images.sh /path/to/scratch/apptainer_cache                # same dir as NXF_APPTAINER_CACHEDIR / apptainer.cacheDir
```
Every image is pinned in `conf/containers.config`.

## Code layout

```
main.nf                    entry point: validate params, run the --module workflow
workflows/
  process.nf               --module process: chains the subworkflows below, then QC + plots
  de.nf                    --module de: DiffBind, annotation, motifs, DE plots
subworkflows/local/        groups of processes, one step of the process module each
  prepare_genome.nf        bowtie2 indexes (given or built), spike-in index, TxDb
  align_reads.nf           FastQC, trimming, alignment, duplicates, filtering
  spikein_scaling.nf       spike-in counts -> per-sample scale factors (CPM without spike-in)
  tracks_and_peaks.nf      bigWig/bedGraph tracks, MACS3 + SEACR peaks
  consensus_peaks.nf       replicate consensus (IDR / broad) and replicable peaks
modules/local/             one process per tool, grouped by topic
utils/                     plain Groovy functions (no processes)
  params.nf                parameter checks, bowtie2 index helpers
  samplesheet.nf           samples.csv parsing, replicate groups
  de_design.nf             contrasts + process outputs -> DiffBind input sets
bin/                       R scripts called by the processes
conf/                      resources, containers, profiles
examples/                  example cluster and reference configs (not loaded by default)
```

## Inputs

`samples.csv` (FASTQ paths absolute, or relative to `--fastq_dir` when set, otherwise to the sheet):

```
sample,condition,replicate,target,target_type,peak_type,control,fastq_1,fastq_2
CTCF_WT_r1,WT,1,CTCF,TF,narrow,IgG_WT_r1,fq/CTCF_WT_r1_R1.fq.gz,fq/CTCF_WT_r1_R2.fq.gz
K27me3_WT_r1,WT,1,H3K27me3,histone,broad,IgG_WT_r1,...
IgG_WT_r1,WT,1,IgG,control,,,...
```

* `peak_type` (`narrow`/`broad`) sets peak calling **per sample**: MACS3 narrow vs `--broad`, SEACR stringent vs relaxed.
* `target_type` (`TF`/`histone`/`control`) sets duplicate removal (TF and control: removed; histone: kept), the optional TF fragment-length filter.
* `batch` (optional extra column) is only used by the DE module: batch contrasts and `--de_block_batch`; blank = `none`.
* `control` is optional. Without IgG, SEACR uses a top-fraction threshold (1% narrow, 5% broad).

DE module: the contrasts file(s) are the only extra input, one row per comparison, read as "`numerator` vs `denominator`" (up = higher in `numerator`):

```
contrast,factor,numerator,denominator,target
bP2D_vs_bP_H3K27ac,condition,bP2D,bP,H3K27ac
KOplusRMC_vs_bP2D_H3K27ac,condition,KOplusRMC,bP2D,H3K27ac
```

* `contrast` is the output name (letters, digits, `.`, `_`, `-`; unique). `factor` is `condition` or `batch`; `numerator`/`denominator` are values of that factor. For `condition` they are `condition` values from `samples.csv`; for `batch` they are values of an optional `batch` column in `samples.csv` (`--de_block_batch` uses the same column; blank = `none`).
* The samples are taken from `samples.csv`: non-control samples of `target` in the condition contrasts' conditions (all samples of the target if only batch contrasts). `target` may be left out when `samples.csv` holds one target; one DiffBind run handles one target, so use one contrasts file per target.
* `--contrasts` takes one file, a comma list or a quoted glob (`--contrasts 'data/contrasts_*.csv'`). Each file is an independent DiffBind run (own counting, normalisation, plots, PDF) written to `<outdir>/de/<file name without .csv>/`, so file names must be unique; contrast names only need to be unique within a file.

### Reference files

Reference files are ordinary parameters. Give them on the command line, or collect them in a config passed with `-c`; a flag on the command line overrides the config.

```bash
# command line only
nextflow run main.nf ... --fasta hg38.fa --chrom_sizes hg38.chrom.sizes --gtf genes.gtf --gsize 2913022398 [--blacklist bl.bed]

# or a config holding the same names (see examples/hg38.config)
nextflow run main.nf ... -c examples/hg38.config
```

```groovy
// examples/hg38.config
params {
    bowtie2_index = '/refs/hg38/bowtie2'      // optional: leave out to build it from fasta
    fasta         = '/refs/hg38/hg38.fa'
    chrom_sizes   = '/refs/hg38/hg38.chrom.sizes'
    blacklist     = '/refs/hg38/hg38-blacklist.v2.bed'
    gtf           = '/refs/hg38/gencode.v46.annotation.gtf'
    gsize         = 2913022398
}
```

| Module | Required | Optional |
|---|---|---|
| `process` | `--bowtie2_index` or `--fasta`, `--chrom_sizes`, `--gtf`, `--gsize` | `--blacklist`, `--spikein_fasta` / `--spikein_bowtie2_index` |
| `de` | `--gtf` | `--fasta` (HOMER motifs; skipped without it) |

Every path is checked before anything runs; a missing required parameter or a path that doesn't exist stops the run with one message listing all problems. Without `--bowtie2_index` the index is built from `--fasta` for this run only: it is not published and stays in `work/` (reused with `-resume`; built again in a fresh run). To build once, run `bowtie2-build` yourself and pass the result as `--bowtie2_index`. A bowtie2 index (`--bowtie2_index`, `--spikein_bowtie2_index`) is a folder holding one index or an index prefix, e.g. `/refs/hg38/bowtie2/hg38`; use the prefix when the folder holds several.

## Parameters

All parameters are set with `--name value` on the command line, or in a `-c` config (`params { name = value }`); the command line wins. Defaults are from `nextflow.config`; the `test` profile overrides a few (`conf/test.config`). `null` means unset.

### Run mode and I/O

| Parameter | Default | Description |
|---|---|---|
| `--module` | `process` | `process` (FASTQ → peaks/QC/plots) or `de` (DiffBind) |
| `--input` | `null` | `samples.csv` (both modules) |
| `--fastq_dir` | `null` | Folder holding the FASTQs: relative paths or bare file names in `fastq_1`/`fastq_2` are resolved against it. Unset: paths are read from `samples.csv` as given (absolute, or relative to the sheet). Absolute paths and URLs are never changed |
| `--outdir` | `results` | Output directory. With `--module de` it is the `process` run's output directory (read from), and DE results are written to `<outdir>/de/` |
| `--publish_dir_mode` | `copy` | `copy` or `link` (never symlink); `link` under `-profile slurm` |

### Reference

| Parameter | Default | Description |
|---|---|---|
| `--bowtie2_index` | `null` | Folder with one `*.bt2`/`*.bt2l` index, or an index prefix (`folder/name`). Unset: built from `--fasta` |
| `--fasta` | `null` | Genome FASTA. Required without `--bowtie2_index`; also used by the DE module for HOMER |
| `--chrom_sizes` | `null` | Chromosome sizes file (required, `process`) |
| `--blacklist` | `null` | Blacklist BED (optional) |
| `--gtf` | `null` | Gene annotation, builds the TxDb (required, both modules) |
| `--gsize` | `null` | Effective genome size for MACS3 (required, `process`) |
| `--keep_chroms_regex` | `^chr([0-9]+\|[XY])$` | Chromosomes kept after alignment (drops chrM, unplaced, random, EBV) |

### Spike-in (optional)

Spike-in is off unless `--spikein_fasta` or `--spikein_bowtie2_index` is given (on the command line or in the reference config). When it is on, trimmed reads are also aligned to the spike-in genome, spike-in fragments are counted per sample, and each bigWig and SEACR bedGraph is scaled by `--spikein_constant / spike-in fragments` instead of CPM. Counts are written to `qc/summary.csv` (`spikein_fragments`), which `--module de --de_spikein` reads later.

```bash
# a fasta: the index is built for this run (kept in work/, not published)
--spikein_fasta /path/to/ecoli.fa

# or a ready-made index
--spikein_bowtie2_index /refs/ecoli/bowtie2
```

If both are given, `--spikein_bowtie2_index` is used.

| Parameter | Default | Description |
|---|---|---|
| `--spikein_fasta` | `null` | Spike-in FASTA (e.g. *E. coli*, dm6); the index is built from it |
| `--spikein_bowtie2_index` | `null` | Existing spike-in index (folder or prefix); used instead of `--spikein_fasta` |
| `--spikein_constant` | `10000` | Scaling constant: bigWig = raw × (constant / spike-in fragments) |
| `--spikein_min_reads` | `1000` | Run fails if a sample has fewer spike-in fragments (`test`: 100) |

### Alignment and filtering

| Parameter | Default | Description |
|---|---|---|
| `--min_mapq` | `30` | Minimum MAPQ |
| `--dedup_tf` | `true` | Remove duplicates in TF samples |
| `--dedup_histone` | `false` | Remove duplicates in histone samples |
| `--dedup_control` | `true` | Remove duplicates in control (IgG) samples |
| `--tf_fragment_max` | `0` | If > 0, TF peaks are called from fragments ≤ this length only |

### Peak calling and consensus

| Parameter | Default | Description |
|---|---|---|
| `--macs3_narrow_args` | `-p 0.01 --keep-dup all` | MACS3 arguments for `narrow` samples |
| `--macs3_qvalue` | `0.01` | Published narrow peaks: q ≤ this (the relaxed set feeds IDR) |
| `--macs3_broad_args` | `--broad --broad-cutoff 0.1 --keep-dup all` | MACS3 arguments for `broad` samples |
| `--seacr_narrow_mode` | `stringent` | SEACR mode for `narrow` samples |
| `--seacr_broad_mode` | `relaxed` | SEACR mode for `broad` samples |
| `--seacr_top_narrow` | `0.01` | SEACR top-fraction threshold when there is no IgG (narrow) |
| `--seacr_top_broad` | `0.05` | SEACR top-fraction threshold when there is no IgG (broad) |
| `--idr_threshold` | `0.05` | IDR cutoff for narrow replicate consensus |
| `--consensus_min_reps` | `2` | A peak is kept as replicable if it is found in at least this many replicates of its condition (capped at the number available); also the broad-consensus rule |

### Annotation (DE module) and signal

| Parameter | Default | Description |
|---|---|---|
| `--promoter_upstream` | `3000` | bp upstream of the TSS defining the promoter |
| `--promoter_downstream` | `0` | bp downstream of the TSS defining the promoter |
| `--tss_window` | `3000` | Half-window (bp) for TSS signal profiles/heatmaps |
| `--homer_size` | `200` | DE motifs: region size (bp) around the centre of each up/down site |
| `--homer_min_sites` | `20` | DE motifs: skip HOMER for an up/down set smaller than this |
| `--homer_denovo` | `false` | DE motifs: also run de novo discovery (otherwise known motifs only) |

### Differential binding (`--module de`)

| Parameter | Default | Description |
|---|---|---|
| `--contrasts` | `null` | contrasts file, comma list or quoted glob (`contrast,factor,numerator,denominator[,target]`); one DiffBind run and output folder per file; also selects the samples from `--input` |
| `--de_min_overlap` | `2` | DiffBind sites (MACS3 peaks merged across samples) must be present in ≥ this many samples |
| `--de_summits` | `null` | Re-centre sites on summits ± this many bp; `false` = `summits = FALSE` in `dba.count` (no re-centring; passed to R as upper-case `FALSE`); `0` is a different setting (re-centre, ±0 bp) and is passed as the integer `0`. `null` = auto: `200` for narrow peaks, `summits = FALSE` for broad (re-centring would shrink broad domains to a small window) |
| `--de_normalize` | `lib` | `lib`, `RLE` or `TMM` |
| `--de_method` | `deseq2` | `deseq2` or `edger` |
| `--de_fit_type` | `local` | DESeq2 dispersion fit: `local`, `parametric` or `mean` |
| `--de_block_batch` | `false` | Block on the `batch` column |
| `--de_spikein` | `false` | Use spike-in fragment counts from the process run as library sizes |
| `--de_signal_window` | `1500` | Half-window (bp) around differential-site summits for the DE signal heatmaps/profiles (needs `bigwig/` from the process run) |
| `--de_fdr` | `0.05` | FDR threshold for significant sites |
| `--de_lfc` | `0` | Log2 fold-change threshold |

### Resources

| Parameter | Default | Description |
|---|---|---|
| `--max_cpus` | `16` | Cap on CPUs for any single task (`test`: 4) |
| `--max_memory` | `64.GB` | Cap on memory for any single task (`test`: 8.GB) |
| `--max_time` | `48.h` | Cap on wall time for any single task (`test`: 1.h) |
| `--slurm_queue` | `null` | Slurm partition (`-profile slurm`) |
| `--slurm_options` | `null` | Extra Slurm `clusterOptions` string |

## Key methods

| Step | Setting |
|---|---|
| Alignment | Bowtie2 `--local --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700` (spike-in adds `--no-overlap --no-dovetail`) |
| Filtering | MAPQ ≥ 30, proper pairs, primary, canonical chromosomes, blacklist, orphan mates removed |
| Tracks | `bamCoverage --binSize 1 --extendReads`, fragments per million (1e6 / properly paired fragments); with spike-in: raw × (`--spikein_constant` / spike-in fragments) |
| Peaks | MACS3 `-f BEDPE` (narrow: `-p 0.01` relaxed set → published q ≤ 0.01; broad: `--broad --broad-cutoff 0.1`), SEACR 1.3 |
| Replicate consensus | narrow: IDR < 0.05 (all replicate pairs, largest set kept); broad: peaks in ≥ 2 replicates |
| Annotation | ChIPseeker, TxDb built from the GTF, promoter = −3000 to 0 bp, gene IDs without version |
| DE | DiffBind: sites (each sample's replicable MACS3 peaks, `peaks/replicable/`, merged across samples) present in ≥ N samples (default 2), re-centred on summits (`summits = 200` for narrow peaks; `summits = FALSE` for broad, so domains are counted over their full interval), counted and normalised once, one DESeq2/edgeR analysis per contrast, optional batch blocking. The run fails if the orientation check finds DiffBind's numerator/denominator don't match the request. DESeq2 dispersion fit `--de_fit_type local` (DiffBind default); if the local fit fails on a small site set, the run retries with `mean` and logs a warning. |
| DE with spike-in | `--de_spikein` uses the spike-in fragment counts from the process run (`qc/summary.csv`) as DiffBind library sizes, with library-size normalisation. This matches DiffBind's own spike-in scheme without needing `csaw`. |

## Plots (`plot/plots_DDMMYY.pdf`, ggplot2)

| Module | Sections |
|---|---|
| `process` | **Quality control**: alignment, spike-in, fragment length, preseq, fingerprint, peak counts / FRiP / width, 5 kb-bin correlation and PCA (top 5000 bins by variance). **Signal**: mean profiles and heatmaps over protein-coding gene TSSs (`TSS`, ± `--tss_window`) and over each replicate-consensus peak set (`peak_center`); heatmaps show up to 1500 regions sampled evenly across the signal-ranked list. |
| `de` | **Differential binding**: overview (correlation, PCA of normalised counts), annotation of the DiffBind sites, per-contrast volcano / PCA, plus signal heatmaps and mean profiles of up and down sites around their summits (`--de_signal_window`, up to 1000 sites per group). |

"Replicate-consensus peaks" are the per-group sets built from replicates (narrow: IDR-optimal pair; broad: peaks in ≥ `--consensus_min_reps` replicates). "DiffBind sites" are DiffBind's own merge of the per-sample MACS3 peaks.

## Outputs (no duplicated information)

```
results/
├── bam/                <sample>.bam(.bai), <sample>.spikein.bam(.bai) (spike-in runs only)
├── bigwig/             <sample>_1bp_cpm.bw | <sample>_1bp_spikein.bw (fragments per million or spike-in scaled; one per sample)
├── peaks/macs3/        <sample>_peaks.narrowPeak + _summits.bed | <sample>_peaks.broadPeak
├── peaks/seacr/        <sample>_seacr.bed
├── peaks/replicable/   <sample>_replicable_peaks.narrowPeak|broadPeak   (MACS3 peaks found in ≥ 2 replicates; DiffBind input)
├── consensus/          <target>_<condition|all>.replicate_consensus.bed   (replicate-consensus peaks)
├── qc/                 multiqc_report.html, summary.csv
├── plot/               plots_DDMMYY.pdf
└── pipeline_info/      timeline, report, trace
results/de/
├── <contrasts file>/       one folder per contrasts file (e.g. H3K27ac/)
│   ├── dba_object.rds, normalized_counts.csv
│   ├── <contrast>/         all_tested_sites_annotated.csv, up.bed, down.bed, {up,down}_knownResults.txt (HOMER, background = all DiffBind sites), {up,down}_homerMotifs.all.motifs (`--homer_denovo` only)
│   └── plot/               plots_DDMMYY.pdf
└── pipeline_info/          timeline, report, trace
```

## Running notes

* Publishing: `copy` by default, hard links (`link`) under `-profile slurm`. Symlinks are rejected. Hard links need `work/` and `--outdir` on the same filesystem.
* The work directory is never cleaned automatically (`cleanup = false`), so `-resume` always works. Remove it yourself with `nextflow clean` when you no longer need it.
* Resource requests are capped by `--max_cpus/--max_memory/--max_time`. Tasks retry with more memory/time on OOM or time-limit exits.
