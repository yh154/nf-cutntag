# nf-cutntag — CUT&Tag pipeline (TFs + histone marks)

Nextflow pipeline with two modules:

* `--module process` (default): FASTQ → filtered BAM, bigWig tracks, per-sample peaks (MACS3 + SEACR), replicate-consensus peaks, QC report and a PDF of plots.
* `--module de`: differential binding (DiffBind) between conditions or batches of processed samples, with peak annotation, motifs (HOMER) and plots.

## Quick start

```bash
# local test (Docker)
python3 assets/test/make_test_data.py                        # once: writes assets/test/data/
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

Run `--module de` with the same `--outdir` as the process run. On a cluster, pull the container images once before the first run:
```bash
export APPTAINER_CACHEDIR=/path/to/scratch/apptainer_cache/.layers
assets/pull_images.sh /path/to/scratch/apptainer_cache                # same dir as NXF_APPTAINER_CACHEDIR / apptainer.cacheDir
```

## Inputs

### Sample sheet (`--input`)

FASTQ paths are absolute, or relative to `--fastq_dir` when set, otherwise to the sheet.

```
sample,condition,replicate,target,target_type,peak_type,control,fastq_1,fastq_2
CTCF_WT_r1,WT,1,CTCF,TF,narrow,IgG_WT_r1,fq/CTCF_WT_r1_R1.fq.gz,fq/CTCF_WT_r1_R2.fq.gz
K27me3_WT_r1,WT,1,H3K27me3,histone,broad,IgG_WT_r1,...
IgG_WT_r1,WT,1,IgG,control,,,...
```

* `peak_type`: `narrow` or `broad`, per sample.
* `target_type`: `TF`, `histone` or `control`. Duplicates are removed for TF and control samples and kept for histone samples (see `--dedup_*`).
* `control`: optional IgG sample for this sample.
* `batch`: optional extra column, used only by `--module de`. Blank = `none`. To use batch, add a `batch` column to the sample sheet. Then either set `--de_block_batch` to correct for it, or write contrasts with `factor = batch` to compare batches directly.

### Contrasts (`--contrasts`, DE module)

One row per comparison, read as "`numerator` vs `denominator`" (up = higher in `numerator`):

```
contrast,factor,numerator,denominator,target
bP2D_vs_bP_H3K27ac,condition,bP2D,bP,H3K27ac
KOplusRMC_vs_bP2D_H3K27ac,condition,KOplusRMC,bP2D,H3K27ac
```

* `contrast`: output name (letters, digits, `.`, `_`, `-`), unique within the file.
* `factor`: `condition` or `batch`. `numerator` and `denominator` are values of that column in the sample sheet.
* `target`: may be left out when the sample sheet holds one target. Use one contrasts file per target.
* The samples analysed are the target's non-control samples in the conditions named by the condition contrasts (all of the target's samples if there are only batch contrasts).
* `--contrasts` takes one file, a comma list or a quoted glob (`'data/contrasts_*.csv'`). Each file is analysed on its own and written to `<outdir>/de/<file name without .csv>/`, so file names must be unique.

### Reference files

Give them on the command line, or collect them in a config passed with `-c` (a flag on the command line overrides the config):

```bash
nextflow run main.nf ... --fasta hg38.fa --chrom_sizes hg38.chrom.sizes --gtf genes.gtf --gsize 2913022398 [--blacklist bl.bed]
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

A bowtie2 index is a folder holding one index, or an index prefix such as `/refs/hg38/bowtie2/hg38`. Without `--bowtie2_index`, the index is built from `--fasta` in `work/` and is not published. To reuse an index across runs, build it with `bowtie2-build` and pass it as `--bowtie2_index`.

### Spike-in (optional)

Give `--spikein_fasta` (index built for the run) or `--spikein_bowtie2_index` (used if both are given). Tracks are then scaled by `--spikein_constant / spike-in fragments` instead of CPM, and the counts are written to `qc/summary.csv`. Use `--module de --de_spikein` to use them as DiffBind library sizes.

## Parameters

Set with `--name value` or in a `-c` config (`params { name = value }`). Defaults are from `nextflow.config`; the `test` profile overrides a few. `null` means unset.

### Run mode and I/O

| Parameter | Default | Description |
|---|---|---|
| `--module` | `process` | `process` or `de` |
| `--input` | `null` | Sample sheet (both modules) |
| `--fastq_dir` | `null` | Folder that relative FASTQ paths in the sample sheet are resolved against |
| `--outdir` | `results` | Output directory. For `--module de`: the process run's output directory; DE results go to `<outdir>/de/` |
| `--publish_dir_mode` | `copy` | `copy` or `link` (`link` under `-profile slurm`; needs `work/` and `--outdir` on the same filesystem) |

### Reference

| Parameter | Default | Description |
|---|---|---|
| `--bowtie2_index` | `null` | Bowtie2 index folder or prefix. Unset: built from `--fasta` |
| `--fasta` | `null` | Genome FASTA. Required without `--bowtie2_index`; also used by the DE module for HOMER |
| `--chrom_sizes` | `null` | Chromosome sizes file (required, `process`) |
| `--blacklist` | `null` | Blacklist BED (optional) |
| `--gtf` | `null` | Gene annotation (required, both modules) |
| `--gsize` | `null` | Effective genome size for MACS3 (required, `process`) |
| `--keep_chroms_regex` | `^chr([0-9]+\|[XY])$` | Chromosomes kept after alignment |

### Spike-in

| Parameter | Default | Description |
|---|---|---|
| `--spikein_fasta` | `null` | Spike-in FASTA (e.g. *E. coli*, dm6) |
| `--spikein_bowtie2_index` | `null` | Spike-in bowtie2 index (folder or prefix) |
| `--spikein_constant` | `10000` | Scaling constant: track = raw × (constant / spike-in fragments) |
| `--spikein_min_reads` | `1000` | Run fails if a sample has fewer spike-in fragments |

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
| `--macs3_qvalue` | `0.01` | Published narrow peaks: q ≤ this |
| `--macs3_broad_args` | `--broad --broad-cutoff 0.1 --keep-dup all` | MACS3 arguments for `broad` samples |
| `--seacr_narrow_mode` | `stringent` | SEACR mode for `narrow` samples |
| `--seacr_broad_mode` | `relaxed` | SEACR mode for `broad` samples |
| `--seacr_top_narrow` | `0.01` | SEACR top-fraction threshold without IgG (narrow) |
| `--seacr_top_broad` | `0.05` | SEACR top-fraction threshold without IgG (broad) |
| `--idr_threshold` | `0.05` | IDR cutoff for narrow replicate consensus |
| `--consensus_min_reps` | `2` | Replicates a peak must be found in to count as replicable (and for broad consensus) |

### Annotation, signal and motifs

| Parameter | Default | Description |
|---|---|---|
| `--promoter_upstream` | `3000` | bp upstream of the TSS defining the promoter |
| `--promoter_downstream` | `0` | bp downstream of the TSS defining the promoter |
| `--tss_window` | `3000` | Half-window (bp) for TSS signal profiles/heatmaps |
| `--homer_size` | `200` | DE motifs: region size (bp) around each up/down site |
| `--homer_min_sites` | `20` | DE motifs: skip HOMER for an up/down set smaller than this |
| `--homer_denovo` | `false` | DE motifs: also run de novo discovery |

### Differential binding (`--module de`)

| Parameter | Default | Description |
|---|---|---|
| `--contrasts` | `null` | Contrasts file, comma list or quoted glob |
| `--de_min_overlap` | `2` | Sites must be present in at least this many samples |
| `--de_summits` | `null` | Re-centre sites on summits ± this many bp; `false` = no re-centring. Unset: `200` for narrow peaks, `false` for broad |
| `--de_normalize` | `lib` | `lib`, `RLE` or `TMM` |
| `--de_method` | `deseq2` | `deseq2` or `edger` |
| `--de_fit_type` | `local` | DESeq2 dispersion fit: `local`, `parametric` or `mean` |
| `--de_block_batch` | `false` | Block on the `batch` column |
| `--de_spikein` | `false` | Use spike-in fragment counts from the process run as library sizes |
| `--de_signal_window` | `1500` | Half-window (bp) around differential-site summits for signal heatmaps/profiles |
| `--de_fdr` | `0.05` | FDR threshold for significant sites |
| `--de_lfc` | `0` | Log2 fold-change threshold |

### Resources

| Parameter | Default | Description |
|---|---|---|
| `--max_cpus` | `16` | Cap on CPUs for any single task |
| `--max_memory` | `64.GB` | Cap on memory for any single task |
| `--max_time` | `48.h` | Cap on wall time for any single task |
| `--slurm_queue` | `null` | Slurm partition (`-profile slurm`) |
| `--slurm_options` | `null` | Extra Slurm `clusterOptions` string |

The work directory is not cleaned automatically, so `-resume` always works; remove it with `nextflow clean` when no longer needed.
