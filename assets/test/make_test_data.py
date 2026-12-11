#!/usr/bin/env python3
"""Generate a tiny synthetic paired-end CUT&Tag dataset for `-profile test` (pure stdlib, deterministic).

The samples come from samples.csv next to this script (one source of truth): each row's target,
condition and batch decide how its reads are simulated. Files written to <outdir> (default: ./data):

  genome.fa, genome.chrom.sizes  chr1 (700 kb) + chr2 (500 kb) = 1.2 Mb (test gsize), + chrM (5 kb, filtered out)
  genes.gtf                      40 genes (gene/transcript/exon), versioned IDs, gene_name, gene_type
  truth.bed                      simulated sites/domains: chrom, start, end, target, KO effect, batch effect
  blacklist.bed                  one 2 kb region that receives reads in every sample (must be removed)
  ecoli.fa                       60 kb spike-in genome; 0.8-2.5% of each sample's fragments come from it
  fastq/<sample>_R{1,2}.fq.gz    2x50 bp, Nextera read-through on short fragments, ~6% PCR duplicates

Signal:
  CTCF (TF, narrow)       70 sites, each carrying a CTCF motif: 46 constant, 12 up in KO, 12 down in KO
  H3K27me3 (histone, broad) 24 domains of 4-12 kb: 16 constant, 4 up in KO, 4 down in KO
  batch effect            8 CTCF sites and 4 H3K27me3 domains (all among the constant ones) are 3x stronger in b2,
                          so the b2_vs_b1 contrast has true positives and --de_block_batch has something to remove
  IgG (control)           background only

Usage: python3 make_test_data.py [outdir]
"""
import csv
import gzip
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data")
FQ = os.path.join(OUT, "fastq")
os.makedirs(FQ, exist_ok=True)
rng = random.Random(20241211)

CHROMS = {"chr1": 700_000, "chr2": 500_000}
CHRM = 5_000
SPIKE_LEN = 60_000
READ_LEN = 50
PAIRS = {"TF": 30_000, "histone": 40_000, "control": 20_000}   # per sample, before duplicates
ADAPTER1 = "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"   # Nextera (Tn5) read-through
ADAPTER2 = "CTGTCTCTTATACACATCTGACGCTGCCGACGA"
CTCF_MOTIF = "CCACCAGGGGGCGC"
COMP = str.maketrans("ACGTN", "TGCAN")
QUAL = "F" * READ_LEN


def revcomp(s):
    return s.translate(COMP)[::-1]


def rand_seq(n):
    return "".join(rng.choices("ACGT", k=n))


def write_fasta(path, seqs):
    with open(path, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


# ---------------- layout: non-overlapping regions ----------------
taken = {c: [] for c in CHROMS}


def place(width, pad=3_000, chroms=None):
    """A free [start, end) of this width, at least pad bp from anything placed before."""
    chroms = chroms or list(CHROMS)
    for _ in range(100_000):
        c = rng.choice(chroms)
        s = rng.randint(5_000, CHROMS[c] - width - 5_000)
        if all(s + width + pad <= a or s >= b + pad for a, b in taken[c]):
            taken[c].append((s, s + width))
            return c, s, s + width
    sys.exit("make_test_data.py: genome too small for the requested layout")


BLACK = place(2_000)
genes = []
for i in range(40):
    c, s, e = place(rng.randint(3_000, 9_000), pad=1_500)
    genes.append((c, s, e, "+" if i % 2 == 0 else "-", i))

domains = [place(rng.randint(4_000, 12_000)) for _ in range(24)]   # big regions first, so they still fit

# TF sites: a third near promoters (just upstream of a TSS), the rest distal
tf_sites = []
for c, s, e, strand, i in genes[:24]:
    tss = s if strand == "+" else e
    tf_sites.append((c, tss - 400 if strand == "+" else tss + 400))
while len(tf_sites) < 70:
    c, s, e = place(400, pad=2_000)
    tf_sites.append((c, (s + e) // 2))


def classes(n, n_up, n_down, n_batch):
    """Shuffled per-feature labels: (condition effect, batch effect)."""
    cond = ["const"] * (n - n_up - n_down) + ["up"] * n_up + ["down"] * n_down
    rng.shuffle(cond)
    const_idx = [i for i, k in enumerate(cond) if k == "const"]
    batch = set(rng.sample(const_idx, n_batch))
    return [(k, i in batch) for i, k in enumerate(cond)]


tf_class = classes(len(tf_sites), 12, 12, 8)
dom_class = classes(len(domains), 4, 4, 4)

# ---------------- genome ----------------
genome = {c: list(rand_seq(n)) for c, n in CHROMS.items()}
for c, centre in tf_sites:                       # plant a CTCF motif at every TF site
    s = centre - len(CTCF_MOTIF) // 2
    genome[c][s:s + len(CTCF_MOTIF)] = CTCF_MOTIF if rng.random() < 0.5 else revcomp(CTCF_MOTIF)
genome = {c: "".join(s) for c, s in genome.items()}
genome["chrM"] = rand_seq(CHRM)
spike = {"ecoli": rand_seq(SPIKE_LEN)}

write_fasta(os.path.join(OUT, "genome.fa"), genome)
write_fasta(os.path.join(OUT, "ecoli.fa"), spike)
with open(os.path.join(OUT, "genome.chrom.sizes"), "w") as fh:
    for c, s in genome.items():
        fh.write(f"{c}\t{len(s)}\n")
with open(os.path.join(OUT, "blacklist.bed"), "w") as fh:
    fh.write(f"{BLACK[0]}\t{BLACK[1]}\t{BLACK[2]}\tsynthetic_blacklist\n")

with open(os.path.join(OUT, "genes.gtf"), "w") as gtf:
    for c, s, e, strand, i in sorted(genes):
        gid, ver = f"ENSG{100000 + i:011d}", rng.randint(1, 9)
        gtype = "lncRNA" if i % 7 == 0 else "protein_coding"
        ag = f'gene_id "{gid}.{ver}"; gene_name "GENE{i + 1}"; gene_type "{gtype}";'
        at = ag + f' transcript_id "ENST{100000 + i:011d}.1"; transcript_type "{gtype}";'
        gtf.write(f"{c}\tsynthetic\tgene\t{s + 1}\t{e}\t.\t{strand}\t.\t{ag}\n")
        gtf.write(f"{c}\tsynthetic\ttranscript\t{s + 1}\t{e}\t.\t{strand}\t.\t{at}\n")
        L = e - s
        for n, (es, ee) in enumerate([(s, s + 400), (s + L // 2, s + L // 2 + 300), (e - 500, e)], 1):
            gtf.write(f"{c}\tsynthetic\texon\t{es + 1}\t{ee}\t.\t{strand}\t.\t{at} exon_number \"{n}\";\n")


# ground truth for checking DE calls: target, KO effect (const/up/down), whether b2 is 3x stronger
with open(os.path.join(OUT, "truth.bed"), "w") as fh:
    for (c, centre), (kind, batchy) in sorted(zip(tf_sites, tf_class)):
        fh.write(f"{c}\t{centre - 100}\t{centre + 100}\tCTCF\t{kind}\t{'b2_up' if batchy else 'none'}\n")
    for (c, ds, de), (kind, batchy) in sorted(zip(domains, dom_class)):
        fh.write(f"{c}\t{ds}\t{de}\tH3K27me3\t{kind}\t{'b2_up' if batchy else 'none'}\n")


# ---------------- reads ----------------
def effect(cls, cond, batch):
    kind, batchy = cls
    w = 1.0
    if kind == "up":
        w = 3.0 if cond == "KO" else 1.0
    elif kind == "down":
        w = 0.3 if cond == "KO" else 1.0
    if batchy and batch == "b2":
        w *= 3.0
    return w * rng.uniform(0.7, 1.4)            # replicate-to-replicate noise


def pick(weights, total):
    x, acc = rng.random() * total, 0.0
    for i, w in enumerate(weights):
        acc += w
        if x <= acc:
            return i
    return len(weights) - 1


def tf_len():
    return max(30, int(rng.gauss(140, 45)))


def nuc_len():
    r = rng.random()
    if r < 0.70:
        return int(rng.gauss(185, 25))
    if r < 0.90:
        return int(rng.gauss(350, 30))
    return rng.randint(80, 130)


def mutate(seq):
    if rng.random() < 0.5:                       # ~1 error per read on half the reads
        i = rng.randrange(len(seq))
        seq = seq[:i] + rng.choice("ACGT") + seq[i + 1:]
    return seq


def pair(src, c, s, flen):
    seq = src[c][s:s + flen]
    if s < 0 or len(seq) < flen:
        return None
    rc = revcomp(seq)
    r1, r2 = (seq + ADAPTER1)[:READ_LEN], (rc + ADAPTER2)[:READ_LEN]   # read-through only when flen < READ_LEN
    return mutate(r1), mutate(r2)


def background(flen):
    c = rng.choices(list(CHROMS), weights=list(CHROMS.values()))[0]
    return genome, c, rng.randint(0, CHROMS[c] - flen - 1)


def simulate(row):
    ttype, cond, batch = row["target_type"], row["condition"], row["batch"] or "b1"
    n_pairs = int(PAIRS[ttype] * rng.uniform(0.85, 1.15))
    spike_frac = rng.uniform(0.008, 0.025)
    signal_frac = {"TF": 0.55, "histone": 0.55, "control": 0.0}[ttype]
    if ttype == "TF":
        w = [effect(k, cond, batch) for k in tf_class]
    elif ttype == "histone":
        w = [effect(k, cond, batch) * (d[2] - d[1]) / 8_000 for k, d in zip(dom_class, domains)]
    total = sum(w) if ttype != "control" else 0
    # signal reads scale with the total enrichment, so unchanged sites keep their coverage when others gain or
    # lose signal (otherwise every constant site would look slightly "down" in KO and DE would call it)
    if ttype == "TF":
        signal_frac *= total / len(tf_class)
    elif ttype == "histone":
        signal_frac *= total / sum((d[2] - d[1]) / 8_000 for d in domains)
    pairs = []
    while len(pairs) < n_pairs:
        r = rng.random()
        flen = tf_len() if ttype == "TF" else nuc_len()
        if r < spike_frac:
            src, c, s = spike, "ecoli", rng.randint(0, SPIKE_LEN - flen - 1)
        elif r < spike_frac + 0.03:
            src, c, s = genome, "chrM", rng.randint(0, CHRM - flen - 1)
        elif r < spike_frac + 0.05:
            src, c, s = genome, BLACK[0], rng.randint(BLACK[1], BLACK[2] - flen)
        elif r < spike_frac + 0.05 + signal_frac:
            i = pick(w, total)
            if ttype == "TF":
                c, centre = tf_sites[i]
                src, s = genome, centre + int(rng.gauss(0, 30)) - flen // 2
            else:
                c, ds, de = domains[i]
                src, s = genome, rng.randint(ds, de - flen)
        else:
            src, c, s = background(flen)
        p = pair(src, c, s, flen)
        if p is None:
            continue
        pairs.append(p)
        if rng.random() < 0.06:                  # PCR duplicate
            pairs.append(p)
    rng.shuffle(pairs)
    name = row["sample"]
    for mate, path in ((0, row["fastq_1"]), (1, row["fastq_2"])):
        with gzip.open(os.path.join(OUT, "fastq", os.path.basename(path)), "wt", compresslevel=4) as fh:
            for i, p in enumerate(pairs):
                fh.write(f"@{name}.{i} {mate + 1}:N:0\n{p[mate]}\n+\n{QUAL[:len(p[mate])]}\n")
    return len(pairs)


with open(os.path.join(HERE, "samples.csv")) as fh:
    rows = list(csv.DictReader(fh))
for row in rows:
    n = simulate(row)
    print(f"{row['sample']}: {n} read pairs")
print("wrote test data to", OUT)
