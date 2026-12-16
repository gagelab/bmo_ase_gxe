"""
10_peak_variant_proximity.py
-----------------------------
Test whether genotype-specific DAP-seq peaks sit in more polymorphic
sequence than shared peaks, within gene promoter regions.

Hypothesis (from prior work): allele-specific TF binding is enriched
for nearby sequence variation. The prediction is that B73-specific and
Mo17-specific peaks have more Mo17/B73 variants within a flanking window
than shared peaks do.

For each peak that overlaps a gene's promoter window (as written by
scripts/3_dap_seq_analysis.py; -2000/+500 bp around the TSS), count all
Mo17 variants (SNPs + small indels + large indels) whose B73 span overlaps
the peak extended by FLANK bp on each side.

Variant spans: each variant covers the B73 bases [POS, END], where END is
POS + len(REF) - 1, or the INFO END= value if larger. A SNP covers 1 bp; a
deletion in Mo17 covers every B73 base it removes. Counting by span (rather
than by POS alone) means a peak inside a large indel is counted as
polymorphic even when the indel starts outside the window.

Mo17-specific peaks: the Mo17-directory narrowPeak files are in Mo17
coordinates. As in scripts/3_dap_seq_analysis.py, use the CrossMap-lifted B73
interval in columns 11-13 of *_specific_withcoords.tsv. Peaks that did not
lift to B73 are absent from those files.

Unit of replication: one peak locus is often bound by several TFs, so the
same variants would be counted once per TF if every peak-in-promoter instance
were a data point. Instead, variant counts are averaged within each gene and
peak class, and each gene contributes one value per class to the tests.

Tests performed (one value per gene):
  1. Within genes: genotype-specific vs shared, B73-specific vs shared,
     Mo17-specific vs shared. Wilcoxon signed-rank on the per-gene
     difference, among genes that have both peak classes.
  2. Split by gene type (GxE-ASE vs background).
  3. Interaction: is the per-gene difference (genotype-specific minus
     shared) larger in GxE genes than in background genes? Mann-Whitney U.

Reads:
  results/dap_seq_per_gene.tsv
  data/GxE_gene_IDs.txt
  data/background_gene_IDs.txt
  data/Mo17_toB73v5_paf_syri_noStartPOS0_SNPs.vcf
  data/Mo17_toB73v5_paf_syri_noStartPOS0_INDELs_less50bp.vcf
  data/Mo17_toB73v5_paf_syri_noStartPOS0_INDELs_more50bp.vcf
  data/epigenome/dap_seq/.../B73v5_.../*specific.narrowPeak
  data/epigenome/dap_seq/.../B73v5_.../*shared.narrowPeak
  data/epigenome/dap_seq/.../Mo17_.../*specific_withcoords.tsv  (cols 11-13)

Writes:
  results/peak_variant_proximity_per_gene.tsv
      gene, is_gxe, and per peak class: number of peak instances and mean
      variant count (n_inst_<class>, mean_var_<class>)

Runtime: ~3-4 min (VCF loading dominates)
"""

import glob, os, re
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, wilcoxon

BASE    = "./"
DATA    = f"{BASE}/data"
RESULTS = f"{BASE}/results"

B73_DIR  = (f"{DATA}/epigenome/dap_seq/normalized_specific_and_shared_peaks/"
            "B73v5_MATCH_Mo17-B73v5_specific_B73v5_shared")
MO17_DIR = (f"{DATA}/epigenome/dap_seq/normalized_specific_and_shared_peaks/"
            "Mo17_MATCH_B73v5-Mo17_specific_Mo17_shared")

DAP_TSV  = f"{RESULTS}/dap_seq_per_gene.tsv"
OUT_TSV  = f"{RESULTS}/peak_variant_proximity_per_gene.tsv"
GXE_FILE = f"{DATA}/GxE_gene_IDs.txt"
BG_FILE  = f"{DATA}/background_gene_IDs.txt"

VCF_FILES = {
    "snp":         f"{DATA}/Mo17_toB73v5_paf_syri_noStartPOS0_SNPs.vcf",
    "small_indel": f"{DATA}/Mo17_toB73v5_paf_syri_noStartPOS0_INDELs_less50bp.vcf",
    "large_indel": f"{DATA}/Mo17_toB73v5_paf_syri_noStartPOS0_INDELs_more50bp.vcf",
}

FLANK = 50    # bp on each side of the peak

# ── 1. Load all variants → per-chrom sorted span arrays ──────────────────────
# Each variant is a 0-based half-open B73 interval [POS-1, END).
print("Loading variants ...", flush=True)
END_RE = re.compile(r"(?:^|;)END=(\d+)")
start_buf = defaultdict(list)
end_buf   = defaultdict(list)
for vtype, path in VCF_FILES.items():
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t", 8)
            if len(parts) < 4:
                continue
            chrom = parts[0].strip()
            if not chrom.startswith("chr"):
                chrom = "chr" + chrom
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            end = pos + max(len(parts[3]), 1) - 1
            if len(parts) > 7:
                m = END_RE.search(parts[7])
                if m:
                    end = max(end, int(m.group(1)))
            start_buf[chrom].append(pos - 1)
            end_buf[chrom].append(end)
            n += 1
    print(f"  {vtype}: {n:,}")

# Starts and ends sorted independently: every span either ends at or before
# a, starts at or after b, or overlaps [a, b), so
#   #overlapping = #(start < b) - #(end <= a)
var_starts = {c: np.sort(np.array(v, dtype=np.int64)) for c, v in start_buf.items()}
var_ends   = {c: np.sort(np.array(v, dtype=np.int64)) for c, v in end_buf.items()}
del start_buf, end_buf
print(f"  Total: {sum(len(v) for v in var_starts.values()):,}")

def count_variants_near(chrom, peak_s, peak_e):
    """Count variants whose span overlaps [peak_s - FLANK, peak_e + FLANK)
    (0-based half-open; peak_e is the BED end)."""
    if chrom not in var_starts:
        return 0
    a, b = peak_s - FLANK, peak_e + FLANK
    return int(np.searchsorted(var_starts[chrom], b, side="left") -
               np.searchsorted(var_ends[chrom],   a, side="right"))

# ── 2. Load peaks ─────────────────────────────────────────────────────────────
print("\nLoading DAP-seq peaks ...", flush=True)

def _tf_b73(fname):
    m = re.search(r"^(.+?)_B73_", os.path.basename(fname))
    return m.group(1) if m else None

def _tf_mo17(fname):
    m = re.search(r"^(.+?)_Mo17_", os.path.basename(fname))
    return m.group(1) if m else None

def load_peaks(peak_dir, tf_extractor, pattern):
    """Return list of (chrom, start, end, tf)."""
    peaks = []
    for fpath in glob.glob(os.path.join(peak_dir, pattern)):
        tf = tf_extractor(fpath)
        if not tf:
            continue
        with open(fpath) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                try:
                    peaks.append((parts[0], int(parts[1]), int(parts[2]), tf))
                except (ValueError, IndexError):
                    continue
    return peaks

b73spec_peaks  = load_peaks(B73_DIR,  _tf_b73,  "*specific.narrowPeak")
def load_mo17_lifted(peak_dir, tf_extractor, pattern):
    """Mo17-specific peaks in B73 coordinates: the CrossMap-lifted interval in
    columns 11-13 of *_specific_withcoords.tsv (columns 1-3 are Mo17
    coordinates). Return list of (chrom, start, end, tf)."""
    peaks = []
    for fpath in glob.glob(os.path.join(peak_dir, pattern)):
        tf = tf_extractor(fpath)
        if not tf:
            continue
        with open(fpath) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                try:
                    chrom = parts[10].strip()
                    s, e = int(parts[11]), int(parts[12])
                except (ValueError, IndexError):
                    continue
                if chrom and e > s:
                    peaks.append((chrom, s, e, tf))
    return peaks

mo17spec_peaks = load_mo17_lifted(MO17_DIR, _tf_mo17, "*specific_withcoords.tsv")
shared_peaks   = load_peaks(B73_DIR,  _tf_b73,  "*shared.narrowPeak")

print(f"  B73-specific peaks:  {len(b73spec_peaks):,}")
print(f"  Mo17-specific peaks: {len(mo17spec_peaks):,} (lifted to B73)")
print(f"  Shared peaks:        {len(shared_peaks):,}")

# ── 3. Load gene info and build promoter index ────────────────────────────────
print("\nLoading gene info ...", flush=True)
dap     = pd.read_csv(DAP_TSV, sep="\t")
gxe_ids = set(open(GXE_FILE).read().split())
bg_ids  = set(open(BG_FILE).read().split()) - gxe_ids

# Per-chromosome sorted list of (prom_s, prom_e, gene, is_gxe)
prom_by_chr = defaultdict(list)
for _, row in dap[dap["is_gxe"] | dap["is_bg"]].iterrows():
    prom_by_chr[row["chr"]].append(
        (int(row["prom_s"]), int(row["prom_e"]),
         row["gene"], row["gene"] in gxe_ids))
for chrom in prom_by_chr:
    prom_by_chr[chrom].sort()

print(f"  GxE genes: {len(gxe_ids):,}   Background genes: {len(bg_ids):,}")

# ── 4. Count nearby variants for each peak-in-promoter instance ───────────────
print("\nScoring peaks ...", flush=True)

def score_peaks(peak_list, peak_type):
    """
    For each peak overlapping a gene promoter, record the number of
    variants within ±FLANK bp of the peak.
    """
    records = []
    by_chr = defaultdict(list)
    for chrom, ps, pe, tf in peak_list:
        by_chr[chrom].append((ps, pe, tf))

    for chrom, peaks in by_chr.items():
        if chrom not in prom_by_chr:
            continue
        proms = prom_by_chr[chrom]
        for ps, pe, tf in peaks:
            for prom_s, prom_e, gene, is_gxe in proms:
                if prom_s >= pe:
                    break    # promoters are sorted; no further overlaps possible
                if prom_e <= ps:
                    continue
                records.append({
                    "peak_type": peak_type,
                    "n_var":     count_variants_near(chrom, ps, pe),
                    "gene":      gene,
                    "is_gxe":    is_gxe,
                    "chrom":     chrom,
                    "start":     ps,
                    "end":       pe,
                    "tf":        tf,
                })
    return records

recs = []
for peak_list, ptype in [(b73spec_peaks,  "B73-specific"),
                         (mo17spec_peaks, "Mo17-specific"),
                         (shared_peaks,   "Shared")]:
    r = score_peaks(peak_list, ptype)
    print(f"  {ptype}: {len(r):,} peak-in-promoter instances")
    recs.extend(r)

df = pd.DataFrame(recs)

# Peak counts by gene set. "instances" counts each peak once per promoter it
# overlaps; "peaks" counts each TF's peak once; "loci" counts each genomic
# interval once however many TFs have a peak there.
print("\n  Peaks in promoters, by gene set:")
print(f"    {'peak type':18s} {'gene set':9s} {'instances':>10s} {'peaks':>8s} "
      f"{'loci':>8s} {'genes':>7s}")
_geno = df["peak_type"].isin(["B73-specific", "Mo17-specific"])
for ptype, pmask in [("B73-specific",      df["peak_type"] == "B73-specific"),
                     ("Mo17-specific",     df["peak_type"] == "Mo17-specific"),
                     ("Genotype-specific", _geno),
                     ("Shared",            df["peak_type"] == "Shared")]:
    for gset, gmask in [("GxE", df["is_gxe"]), ("BG", ~df["is_gxe"]),
                        ("All", pd.Series(True, index=df.index))]:
        sub = df[pmask & gmask]
        print(f"    {ptype:18s} {gset:9s} {len(sub):>10,} "
              f"{len(sub.drop_duplicates(['chrom', 'start', 'end', 'tf'])):>8,} "
              f"{len(sub.drop_duplicates(['chrom', 'start', 'end'])):>8,} "
              f"{sub['gene'].nunique():>7,}")

# ── 5. Per-gene averages ─────────────────────────────────────────────────────
GENO_TYPES = ["B73-specific", "Mo17-specific"]
CLASSES = ["B73-specific", "Mo17-specific", "Genotype-specific", "Shared"]

df["cls"] = df["peak_type"]
geno = df[df["peak_type"].isin(GENO_TYPES)].assign(cls="Genotype-specific")
long = pd.concat([df, geno], ignore_index=True)
agg = (long.groupby(["gene", "is_gxe", "cls"])["n_var"]
           .agg(["size", "mean"]).unstack("cls"))
per_gene = pd.DataFrame(index=agg.index)
for c in CLASSES:
    key = c.replace("-specific", "").lower()
    per_gene[f"n_inst_{key}"] = agg[("size", c)] if ("size", c) in agg else np.nan
    per_gene[f"mean_var_{key}"] = agg[("mean", c)] if ("mean", c) in agg else np.nan
per_gene = per_gene.reset_index()
per_gene.to_csv(OUT_TSV, sep="\t", index=False)
print(f"\n  Per-gene table: {len(per_gene):,} genes -> {OUT_TSV}")

def col(c):
    return "mean_var_" + c.replace("-specific", "").lower()

# ── 6. Statistical tests and reporting (one value per gene) ──────────────────
print("\n" + "=" * 70)
print(f"VARIANTS OVERLAPPING PEAK ±{FLANK} bp  |  per-gene means")
print("=" * 70)

def report_group(label, sub):
    print(f"\n  {label}  (genes with a genotype-specific peak: "
          f"{sub[col('Genotype-specific')].notna().sum():,}; with a shared peak: "
          f"{sub[col('Shared')].notna().sum():,})")
    for c in ["Genotype-specific", "B73-specific", "Mo17-specific"]:
        both = sub[[col(c), col("Shared")]].dropna()
        if len(both) < 2:
            continue
        d = both[col(c)] - both[col("Shared")]
        if (d != 0).sum() < 2:
            continue
        p_gt = wilcoxon(d, alternative="greater").pvalue
        p_2s = wilcoxon(d, alternative="two-sided").pvalue
        print(f"    {c:18s} vs Shared  genes={len(both):,}  "
              f"mean={both[col(c)].mean():.3f} vs {both[col('Shared')].mean():.3f}  "
              f"median diff={d.median():+.2f}  "
              f"Wilcoxon p(>)={p_gt:.4g}  p(2-sided)={p_2s:.4g}")

report_group("ALL GENES", per_gene)
report_group("GxE GENES", per_gene[per_gene["is_gxe"]])
report_group("BG  GENES", per_gene[~per_gene["is_gxe"]])

print(f"\n  INTERACTION — is the per-gene difference (genotype-specific minus "
      f"shared) larger in GxE genes than BG genes?")
for c in ["B73-specific", "Mo17-specific", "Genotype-specific"]:
    d = per_gene[col(c)] - per_gene[col("Shared")]
    d_gxe = d[per_gene["is_gxe"]].dropna()
    d_bg  = d[~per_gene["is_gxe"]].dropna()
    if len(d_gxe) < 2 or len(d_bg) < 2:
        continue
    p = mannwhitneyu(d_gxe, d_bg, alternative="greater").pvalue
    print(f"    {c:18s}  GxE genes={len(d_gxe):,} mean diff={d_gxe.mean():+.3f}  "
          f"BG genes={len(d_bg):,} mean diff={d_bg.mean():+.3f}  "
          f"MWU GxE>BG p={p:.4g}")

print("\nDone.", flush=True)
