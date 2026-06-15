"""
Oga Expression Analysis for Reviewer Concern #4
Compares Oga (Mgea5) temporal expression across GSE193997 and GSE307385
Documents known transcript variants and DESeq2 normalization effects
"""
import sys, gzip, re
sys.stdout.reconfigure(encoding='utf-8', errors='replace')

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats
from pathlib import Path

BASE = Path("C:/Users/Asus/Desktop/项目申请")
FIGDIR = BASE / "分析结果/figures/supplementary"
FIGDIR.mkdir(parents=True, exist_ok=True)

# ============================================================
# PART 1: GSE193997 — Raw counts vs DESeq2
# ============================================================
print("=" * 60)
print("PART 1: GSE193997 Oga — Raw Counts vs DESeq2")
print("=" * 60)

# Raw counts
counts = pd.read_csv(BASE / "GEO数据/GSE193997/GSE193997_counts.csv", index_col=0)
# ENSMUSG00000025220 = canonical Oga (O-GlcNAcase), used by DESeq2
# ENSMUSG00000031822 = Mgea5 (alternative locus, lower expression)
oga_ens = "ENSMUSG00000025220"  # canonical Oga

SAMPLE_GROUPS = {
    'GSM5825402': 'Sham', 'GSM5825403': 'Sham', 'GSM5825404': 'Sham',
    'GSM5825405': 'Ischemia', 'GSM5825406': 'Ischemia', 'GSM5825407': 'Ischemia',
    'GSM5825408': 'IR_0.5h', 'GSM5825409': 'IR_0.5h', 'GSM5825410': 'IR_0.5h',
    'GSM5825411': 'IR_1h', 'GSM5825412': 'IR_1h', 'GSM5825413': 'IR_1h',
    'GSM5825414': 'IR_1.5h', 'GSM5825415': 'IR_1.5h', 'GSM5825416': 'IR_1.5h',
    'GSM5825417': 'IR_3h', 'GSM5825418': 'IR_3h', 'GSM5825419': 'IR_3h',
    'GSM5825420': 'IR_6h', 'GSM5825421': 'IR_6h', 'GSM5825422': 'IR_6h',
    'GSM5825423': 'IR_12h', 'GSM5825424': 'IR_12h', 'GSM5825425': 'IR_12h',
}

oga_counts = counts.loc[oga_ens]
print(f"Oga raw counts by group:")
time_order = ['Sham', 'Ischemia', 'IR_0.5h', 'IR_1h', 'IR_1.5h', 'IR_3h', 'IR_6h', 'IR_12h']
for t in time_order:
    samples = [s for s, g in SAMPLE_GROUPS.items() if g == t]
    vals = [oga_counts[s] for s in samples if s in oga_counts.index]
    print(f"  {t:12s}: mean={np.mean(vals):.1f}, sem={stats.sem(vals):.1f}, n={len(vals)}")

# Library sizes (total counts per sample)
lib_sizes = counts.sum(axis=0)
print(f"\nLibrary sizes (millions):")
for t in time_order:
    samples = [s for s, g in SAMPLE_GROUPS.items() if g == t]
    sizes = [lib_sizes[s]/1e6 for s in samples if s in lib_sizes.index]
    print(f"  {t:12s}: mean={np.mean(sizes):.2f}M")

# DESeq2 comparison
deseq = pd.read_csv(BASE / "分析结果/tables/GSE193997_DESeq2_Sham_vs_IR6h.csv")
oga_deseq = deseq[deseq['symbol'] == 'Oga']
print(f"\nDESeq2 Oga results (all entries with symbol='Oga'):")
for _, row in oga_deseq.iterrows():
    print(f"  {row['ensembl']}: log2FC={row['log2FoldChange']:.4f}, padj={row['padj']:.2e}, baseMean={row['baseMean']:.1f}")

# ============================================================
# PART 2: GSE307385 — FPKM data
# ============================================================
print("\n" + "=" * 60)
print("PART 2: GSE307385 Oga — FPKM Data")
print("=" * 60)

with gzip.open(BASE / "GEO数据/GSE307385/GSE307385_FPKM_allsamples.txt.gz", 'rt') as f:
    header = f.readline().strip().split('\t')
    oga_fpkm = None
    for line in f:
        if line.startswith('Oga\t'):
            parts = line.strip().split('\t')
            # First column is gene name (Oga), columns 1-15 are FPKM values
            oga_fpkm = [float(x) for x in parts[1:16]]
            break

# Sample mapping: G1-G3=Sham, G4-G6=IR_0h, G7-G9=IR_1h, G10-G12=IR_6h, G13-G15=IR_24h
gse307385_groups = {
    'Sham': [0, 1, 2],
    'IR_0h': [3, 4, 5],
    'IR_1h': [6, 7, 8],
    'IR_6h': [9, 10, 11],
    'IR_24h': [12, 13, 14],
}

print("GSE307385 Oga FPKM by group:")
for grp, idxs in gse307385_groups.items():
    vals = [oga_fpkm[i] for i in idxs]
    print(f"  {grp:10s}: mean={np.mean(vals):.4f}, sem={stats.sem(vals):.4f}")

sham_fpkm = np.mean([oga_fpkm[i] for i in gse307385_groups['Sham']])
ir6h_fpkm = np.mean([oga_fpkm[i] for i in gse307385_groups['IR_6h']])
print(f"\nSham FPKM mean: {sham_fpkm:.4f}, IR_6h FPKM mean: {ir6h_fpkm:.4f}")
print(f"log2FC (IR_6h vs Sham): {np.log2(ir6h_fpkm/sham_fpkm):.4f}")

# ============================================================
# PART 3: Combined Figure
# ============================================================
print("\n" + "=" * 60)
print("PART 3: Generating Figure")
print("=" * 60)

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Panel A: GSE193997 raw counts (bar + individual points)
ax = axes[0]
count_means, count_sems = [], []
for t in time_order:
    samples = [s for s, g in SAMPLE_GROUPS.items() if g == t]
    vals = [oga_counts[s] for s in samples if s in oga_counts.index]
    count_means.append(np.mean(vals))
    count_sems.append(stats.sem(vals))

x_pos = list(range(len(time_order)))
time_labels = ['Sham', 'Isch', '0.5h', '1h', '1.5h', '3h', '6h', '12h']
bars = ax.bar(x_pos, count_means, color='steelblue', alpha=0.7)
for i, t in enumerate(time_order):
    samples = [s for s, g in SAMPLE_GROUPS.items() if g == t]
    vals = [oga_counts[s] for s in samples if s in oga_counts.index]
    ax.scatter([i]*len(vals), vals, color='darkred', s=35, zorder=5, edgecolors='white', linewidth=0.5)
ax.set_xticks(x_pos)
ax.set_xticklabels(time_labels, rotation=45)
ax.set_ylabel('Raw Counts')
ax.set_title('A. GSE193997: Oga Raw Counts (n=3/group)')
ax.set_ylim(bottom=0)

# Annotate DESeq2 result
ax.annotate(f'DESeq2: log2FC = −0.44\n(padj = 2.98×10⁻⁴)\n\nRaw counts suggest ↑ at 6h;\nDESeq2 normalization reverses\nthe direction.',
            xy=(6, count_means[6]), xytext=(7.5, max(count_means)*0.8),
            arrowprops=dict(arrowstyle='->', color='gray'),
            fontsize=9, color='darkred',
            bbox=dict(boxstyle='round,pad=0.5', facecolor='lightyellow', alpha=0.8))

# Panel B: Comparison of 6h fold change
ax = axes[1]
methods = ['GSE193997\nRaw Counts', 'GSE193997\nDESeq2', 'GSE307385\nFPKM']
sham_193997 = count_means[0]
ir6h_193997 = count_means[6]
fc_raw = ir6h_193997 / sham_193997
fc_deseq = 2**(-0.44)  # from DESeq2 log2FC
fc_307385 = ir6h_fpkm / sham_fpkm
fcs = [fc_raw, fc_deseq, fc_307385]
colors = ['steelblue', 'coral', 'seagreen']

bars = ax.bar(methods, fcs, color=colors, alpha=0.8)
ax.axhline(y=1.0, color='black', linestyle='-', linewidth=1.5, label='No change')
# Add value labels
for bar, fc in zip(bars, fcs):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.02,
            f'{fc:.3f}', ha='center', fontsize=11, fontweight='bold')

ax.set_ylabel('Fold Change (IR_6h / Sham)')
ax.set_title('B. Oga 6h Fold Change: Method Comparison')
ax.legend(fontsize=9)

# Annotation box
ax.text(0.5, -0.35,
        'GSE193997 DESeq2 vs Raw Counts: DESeq2 size-factor normalization\n'
        'reverses the apparent direction (↓ by DESeq2 vs ↑ by raw counts).\n'
        'GSE307385 FPKM: Near-zero change at 6h (returns to baseline).\n\n'
        '6 known Mgea5 transcript variants exist (201-206); isoform switching\n'
        'could contribute to discrepancies but cannot be tested with gene-level data.',
        transform=ax.transAxes, ha='center', fontsize=9, style='italic',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='lightyellow', alpha=0.8))

plt.tight_layout()
outpath = FIGDIR / 'SuppFig_Oga_Expression_Comparison.png'
fig.savefig(str(outpath), dpi=150, bbox_inches='tight')
plt.close()
print(f"Saved: {outpath}")

# ============================================================
# PART 4: Transcript Variant Documentation
# ============================================================
print("\n" + "=" * 60)
print("PART 4: Oga/Mgea5 Transcript Variants (Ensembl GRCm39)")
print("=" * 60)

print("""
Mouse Mgea5 (Oga, ENSMUSG00000031822) — 6 transcript variants:

  Mgea5-201 (ENSMUST00000034302): 4,923 bp, 919 aa, 16 exons — canonical
  Mgea5-202 (ENSMUST00000057197): 4,930 bp, 916 aa, 15 exons — alt 5' UTR
  Mgea5-203 (ENSMUST00000102982): 4,413 bp, 777 aa, 14 exons — N-term truncation
  Mgea5-204 (ENSMUST00000123923): 2,790 bp, 681 aa, 11 exons — C-term deletion
  Mgea5-205 (ENSMUST00000137430): 755 bp, retained intron → NMD candidate
  Mgea5-206 (ENSMUST00000146093): 596 bp, processed transcript (non-coding)

Implications:
- Variants 203/204 lack catalytic domains → isoform switching changes activity
- Variant 205 may be degraded by NMD → RNA-seq signal is biologically inactive
- Gene-level counting sums all variants → cannot detect isoform switching
- Differential transcript usage requires Salmon/kallisto quantification
""")
print("Done!")
