#!/usr/bin/env python3
"""
ImmuCellAI-mouse 免疫浸润分析 + 可视化
替代 ml_and_immune_analysis.py 中的假 CIBERSORT 部分 (H2 修复)

输入: ImmuCellAI_mouse_abundance_full.csv (34 cell types, ssGSEA 层次归一化)
输出:
  - immune_abundance_heatmap.png
  - immune_sham_vs_IR_barplot.png
  - immune_time_series.png
  - immune_gene_correlation_heatmap.png
  - immune_abundance_stats.csv
"""

import pandas as pd
import numpy as np
from pathlib import Path
import sys

# Load project config (auto-detect root from any subdirectory)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
from config import BASE, DIR_RESULT, DIR_TABLE, DIR_FIG

IMMUNE_FILE = DIR_RESULT / "cibersortx/ImmuCellAI_mouse_abundance_full.csv"
CPM_FILE = DIR_RESULT / "cibersortx/GSE193997_CPM_expression_matrix.txt"
DEGS_FILE = DIR_TABLE / "GSE193997_DESeq2_Sham_vs_IR6h.csv"
OUT_DIR = DIR_FIG
OUT_DIR.mkdir(parents=True, exist_ok=True)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import ttest_ind, pearsonr, spearmanr

plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 8,
    'axes.titlesize': 10, 'axes.labelsize': 9,
    'figure.dpi': 300, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
})

SAMPLE_META = {
    "GSM5825402": ("Sham", "0h"), "GSM5825403": ("Sham", "0h"), "GSM5825404": ("Sham", "0h"),
    "GSM5825405": ("I/R", "1h"), "GSM5825406": ("I/R", "1h"), "GSM5825407": ("I/R", "1h"),
    "GSM5825408": ("Sham", "1h"), "GSM5825409": ("Sham", "1h"), "GSM5825410": ("Sham", "1h"),
    "GSM5825411": ("I/R", "6h"), "GSM5825412": ("I/R", "6h"), "GSM5825413": ("I/R", "6h"),
    "GSM5825414": ("Sham", "6h"), "GSM5825415": ("Sham", "6h"), "GSM5825416": ("Sham", "6h"),
    "GSM5825417": ("I/R", "24h"), "GSM5825418": ("I/R", "24h"), "GSM5825419": ("I/R", "24h"),
    "GSM5825420": ("Sham", "24h"), "GSM5825421": ("Sham", "24h"), "GSM5825422": ("Sham", "24h"),
    "GSM5825423": ("I/R", "72h"), "GSM5825424": ("I/R", "72h"), "GSM5825425": ("I/R", "72h"),
}

print("=" * 60)
print("ImmuCellAI-mouse 免疫浸润分析")

# ─── Load data ───
print("\n1. Loading ImmuCellAI-mouse abundance...")
abundance = pd.read_csv(IMMUNE_FILE, index_col=0)
print(f"   {abundance.shape[1]} cell types × {abundance.shape[0]} samples")

print("2. Loading CPM expression matrix...")
cpm = pd.read_csv(CPM_FILE, sep='\t', index_col=0)
print(f"   {cpm.shape[0]} genes × {cpm.shape[1]} samples")

# ─── Sham vs I/R comparisons at all timepoints ───
print("\n3. Sham vs I/R differential abundance...")

all_stats = []
for tp in ["0h", "1h", "6h", "24h", "72h"]:
    sham_s = [s for s, (c, t) in SAMPLE_META.items() if c == "Sham" and t == tp and s in abundance.index]
    ir_s = [s for s, (c, t) in SAMPLE_META.items() if c == "I/R" and t == tp and s in abundance.index]
    if len(sham_s) < 2 or len(ir_s) < 2:
        continue

    for ct in abundance.columns:
        s_vals = abundance.loc[sham_s, ct].values
        i_vals = abundance.loc[ir_s, ct].values
        t_stat, p_val = ttest_ind(i_vals, s_vals)
        fc = np.mean(i_vals) / max(np.mean(s_vals), 1e-10)
        all_stats.append({
            'TimePoint': tp, 'CellType': ct,
            'Sham_mean': np.mean(s_vals), 'IR_mean': np.mean(i_vals),
            'FoldChange': fc, 'p_value': p_val,
            'log2FC': np.log2(fc) if fc > 0 else -10,
        })

stats_df = pd.DataFrame(all_stats)
stats_df.to_csv(BASE / "分析结果/tables/ImmuCellAI_mouse_all_timepoints_stats.csv", index=False)
print(f"   {len(stats_df)} comparisons saved")

# ─── Figure 1: 6h Sham vs I/R barplot ───
print("\n4. Generating figures...")

stats_6h = stats_df[stats_df['TimePoint'] == '6h'].copy()
stats_6h = stats_6h.sort_values('log2FC')

fig, ax = plt.subplots(figsize=(10, 8))
colors = ['#e74c3c' if fc > 0 else '#3498db' for fc in stats_6h['log2FC']]
bars = ax.barh(range(len(stats_6h)), stats_6h['log2FC'].values, color=colors, edgecolor='white', linewidth=0.5)

# Significance markers
for i, (_, row) in enumerate(stats_6h.iterrows()):
    if row['p_value'] < 0.01:
        x = row['log2FC'] + (0.1 if row['log2FC'] > 0 else -0.1)
        ax.text(x, i, '**', va='center', fontsize=8, fontweight='bold', color='darkred')
    elif row['p_value'] < 0.05:
        x = row['log2FC'] + (0.1 if row['log2FC'] > 0 else -0.1)
        ax.text(x, i, '*', va='center', fontsize=8, fontweight='bold', color='darkred')

ax.set_yticks(range(len(stats_6h)))
ax.set_yticklabels(stats_6h['CellType'].values, fontsize=7)
ax.axvline(0, color='black', lw=0.5)
ax.set_xlabel('log$_2$ Fold Change (I/R 6h vs. Sham)')
ax.set_title('Immune Cell Infiltration Changes at 6h Post-I/R\n(ImmuCellAI-mouse, ssGSEA-based Deconvolution)')
ax.invert_yaxis()

# Legend
from matplotlib.patches import Patch
ax.legend(handles=[
    Patch(facecolor='#e74c3c', label='Increased in I/R'),
    Patch(facecolor='#3498db', label='Decreased in I/R'),
], loc='lower right', fontsize=7)

plt.tight_layout()
fig.savefig(OUT_DIR / 'immune_immucellai_6h_barplot.png', dpi=300)
fig.savefig(OUT_DIR / 'immune_immucellai_6h_barplot.pdf')
plt.close()
print("   -> immune_immucellai_6h_barplot.png")

# ─── Figure 2: Time series of key cell types ───
key_types = ['CD8_Tc', 'CD8_Tem', 'CD8_Tex', 'Macrophage', 'Neutrophils',
             'Monocytes', 'Treg', 'CD4_Tm', 'M1_macrophage', 'M2_macrophage']
key_types = [c for c in key_types if c in abundance.columns]

fig, axes = plt.subplots(2, 5, figsize=(18, 8))
axes = axes.flatten()
time_order = ["0h", "1h", "6h", "24h", "72h"]

for idx, ct in enumerate(key_types):
    ax = axes[idx]
    sham_means, ir_means = [], []
    for tp in time_order:
        sham_s = [s for s, (c, t) in SAMPLE_META.items() if c == "Sham" and t == tp and s in abundance.index]
        ir_s = [s for s, (c, t) in SAMPLE_META.items() if c == "I/R" and t == tp and s in abundance.index]
        if sham_s:
            sham_means.append(np.mean(abundance.loc[sham_s, ct]))
        else:
            sham_means.append(np.nan)
        if ir_s:
            ir_means.append(np.mean(abundance.loc[ir_s, ct]))
        else:
            ir_means.append(np.nan)

    x = np.arange(len(time_order))
    ax.plot(x, sham_means, 'o-', c='#3498db', lw=2, label='Sham', markersize=6)
    ax.plot(x, ir_means, 's-', c='#e74c3c', lw=2, label='I/R', markersize=6)
    ax.set_xticks(x)
    ax.set_xticklabels(time_order, fontsize=7)
    ax.set_title(ct.replace('_', ' '), fontsize=8, fontweight='bold')
    ax.legend(fontsize=6)
    if idx % 5 == 0:
        ax.set_ylabel('Abundance (%)', fontsize=7)

fig.suptitle('Immune Cell Type Dynamics Across I/R Time Course\n(ImmuCellAI-mouse Deconvolution)', fontsize=11, y=1.01)
plt.tight_layout()
fig.savefig(OUT_DIR / 'immune_immucellai_time_series.png', dpi=300)
fig.savefig(OUT_DIR / 'immune_immucellai_time_series.pdf')
plt.close()
print("   -> immune_immucellai_time_series.png")

# ─── Figure 3: Gene-Immune correlation heatmap ───
key_genes = ['Ogt', 'Oga', 'Nfe2l2', 'Keap1', 'Hmox1', 'Nqo1', 'Gclc', 'Gclm',
             'Gpx4', 'Slc7a11', 'Txnrd1', 'Gsr', 'Fth1', 'Ftl1', 'Sqstm1',
             'Ptgs2', 'Acsl4', 'Hif1a', 'Trp53', 'Stat3', 'Ncoa4', 'Atf3']

# Get 6h samples
samples_6h = [s for s in abundance.index if s in
              [g for g, (c, t) in SAMPLE_META.items() if t == "6h"]]
cpm_6h = cpm[samples_6h]
ab_6h = abundance.loc[samples_6h]

# Correlation
corr_data = {}
for gene in key_genes:
    if gene not in cpm_6h.index:
        continue
    gene_expr = cpm_6h.loc[gene]
    corrs = {}
    for ct in ab_6h.columns:
        r, p = spearmanr(gene_expr, ab_6h[ct])
        if not np.isnan(r):
            corrs[ct] = r
    if corrs:
        corr_data[gene] = corrs

corr_df = pd.DataFrame(corr_data).T

# Filter to show only top immune types by mean |r|
top_n = min(20, corr_df.shape[1])
top_types = corr_df.abs().mean().nlargest(top_n).index
corr_plot = corr_df[top_types]

fig, ax = plt.subplots(figsize=(14, 10))
cmap = LinearSegmentedColormap.from_list('rdbu', ['#2166AC', '#F7F7F7', '#B2182B'])
im = ax.imshow(corr_plot.values, aspect='auto', cmap=cmap, vmin=-1, vmax=1)
ax.set_xticks(range(corr_plot.shape[1]))
ax.set_xticklabels(corr_plot.columns, rotation=45, ha='right', fontsize=7)
ax.set_yticks(range(corr_plot.shape[0]))
ax.set_yticklabels(corr_plot.index, fontsize=8, fontstyle='italic')

for i in range(corr_plot.shape[0]):
    for j in range(corr_plot.shape[1]):
        ax.text(j, i, f'{corr_plot.values[i, j]:.2f}', ha='center', va='center', fontsize=5.5)

plt.colorbar(im, ax=ax, label="Spearman ρ")
ax.set_title('Key Gene × Immune Cell Type Correlation\n(GSE193997, 6h samples, ImmuCellAI-mouse)')
plt.tight_layout()
fig.savefig(OUT_DIR / 'immune_gene_correlation_immucellai.png', dpi=300)
fig.savefig(OUT_DIR / 'immune_gene_correlation_immucellai.pdf')
plt.close()
print("   -> immune_gene_correlation_immucellai.png")

# ─── Figure 4: Abundance heatmap (all samples, top cell types) ───
# Select cell types with mean abundance > 0.5%
mean_ab = abundance.mean()
top_cells = mean_ab[mean_ab > 0.005].index.tolist()
ab_plot = abundance[top_cells]

fig, ax = plt.subplots(figsize=(16, 6))
im = ax.imshow(ab_plot.T.values, aspect='auto', cmap='YlOrRd')
ax.set_xticks(range(ab_plot.shape[0]))
ax.set_xticklabels(ab_plot.index, rotation=45, ha='right', fontsize=6)
ax.set_yticks(range(ab_plot.shape[1]))
ax.set_yticklabels(ab_plot.columns, fontsize=7)

# Add condition labels
for i, s in enumerate(ab_plot.index):
    cond, tp = SAMPLE_META.get(s, ('?', '?'))
    color = '#e74c3c' if cond == 'I/R' else '#3498db'
    ax.text(i, -0.8, cond[0], ha='center', fontsize=6, color=color, fontweight='bold')

plt.colorbar(im, ax=ax, label="Cell Fraction")
ax.set_title('Immune Cell Abundance Heatmap\n(ImmuCellAI-mouse, 34 Cell Types)')
plt.tight_layout()
fig.savefig(OUT_DIR / 'immune_immucellai_abundance_heatmap.png', dpi=300)
plt.close()
print("   -> immune_immucellai_abundance_heatmap.png")

# ─── Save summary ───
print("\n5. Saving summary statistics...")

# Find top changes at 6h
top_6h = stats_6h[stats_6h['p_value'] < 0.05].head(15)
print(f"\n   Significant immune changes at 6h (p<0.05): {len(stats_6h[stats_6h['p_value']<0.05])} types")
for _, row in top_6h.iterrows():
    direction = "UP" if row['log2FC'] > 0 else "DOWN"
    p_str = f"**" if row['p_value'] < 0.01 else "*"
    print(f"   {p_str} {row['CellType']:25s}: {direction}, FC={row['FoldChange']:.2f}, p={row['p_value']:.4f}")

print("\n" + "=" * 60)
print("ImmuCellAI-mouse immune analysis complete!")
print(f"\nOutput files ({OUT_DIR}):")
for f in sorted(OUT_DIR.glob("immune_immucellai*")):
    print(f"  {f.name} ({f.stat().st_size/1024:.0f} KB)")
