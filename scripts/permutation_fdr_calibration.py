"""
Permutation FDR Calibration for DESeq2 results (GSE193997).
Addresses reviewer concern: n=3 FDR inflation risk.
Approach:
  1. Stricter threshold analysis (|log2FC| >= 0.5 AND padj < 0.01)
  2. Label-shuffling permutation (100 iterations) for empirical null
  3. Reference: Li et al. (2022) Genome Biology 23:79
"""
import sys, os, warnings
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind, mannwhitneyu
from pathlib import Path

OUT_DIR_TABLES = Path(r"C:\Users\Asus\Desktop\项目申请\分析结果\tables")
OUT_DIR_FIGS = Path(r"C:\Users\Asus\Desktop\项目申请\分析结果\figures")
N_PERMS = 100  # Label shuffling iterations
SEED = 42

os.makedirs(OUT_DIR_TABLES, exist_ok=True)
os.makedirs(OUT_DIR_FIGS, exist_ok=True)

print("=" * 70)
print("Permutation FDR Calibration: GSE193997 (Sham vs IR 6h)")
print(f"Permutations: {N_PERMS}, Reference: Li et al. (2022) Genome Biology")
print("=" * 70)

# ============================================================
# STEP 0: Load data
# ============================================================
print("\n[1/5] Loading data...")
counts = pd.read_csv(r"D:\miri_paper\data\geo\GSE193997\GSE193997_counts.csv", index_col=0)
desq2_res = pd.read_csv(OUT_DIR_TABLES / "GSE193997_DESeq2_Sham_vs_IR6h.csv")
print(f"  Count matrix: {counts.shape}")
print(f"  DESeq2 results: {len(desq2_res)} genes")

# Sample groups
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
groups = [SAMPLE_GROUPS[c] for c in counts.columns]

# Select Sham vs IR 6h
sham_cols = [c for c, g in zip(counts.columns, groups) if g == 'Sham']
ir6h_cols = [c for c, g in zip(counts.columns, groups) if g == 'IR_6h']
print(f"  Sham: {sham_cols} (n={len(sham_cols)})")
print(f"  IR_6h: {ir6h_cols} (n={len(ir6h_cols)})")

# Filter low counts
keep = counts.sum(axis=1) >= 10
counts_filt = counts.loc[keep]
print(f"  Genes after filtering (sum>=10): {len(counts_filt)}")

# log2(CPM+1)
cpm = counts_filt.div(counts_filt.sum(axis=0), axis=1) * 1e6
expr = np.log2(cpm + 1)

# ============================================================
# STEP 1: Stricter threshold analysis
# ============================================================
print("\n[2/5] Stricter threshold analysis...")

thresholds = [
    ("Original (padj<0.05)", None, 0.05),
    ("padj<0.05 & |log2FC|>=0.5", 0.5, 0.05),
    ("padj<0.05 & |log2FC|>=1.0", 1.0, 0.05),
    ("padj<0.01", None, 0.01),
    ("padj<0.01 & |log2FC|>=0.5", 0.5, 0.01),
    ("padj<0.01 & |log2FC|>=1.0", 1.0, 0.01),
]

CORE_GENES = ['Ogt', 'Oga', 'Nfe2l2', 'Keap1', 'Hmox1', 'Nqo1', 'Gclc', 'Gclm',
              'Slc7a11', 'Gpx4', 'Txnrd1', 'Gsr', 'Fth1', 'Ftl1', 'Sqstm1',
              'G6pd', 'Prdx1', 'Acsl4', 'Ptgs2', 'Tfrc', 'Sat1', 'Gsk3a']

threshold_results = []
for label, fc_thresh, p_thresh in thresholds:
    res = desq2_res.copy()
    mask = res['padj'].notna() & (res['padj'] < p_thresh)
    if fc_thresh is not None:
        mask = mask & (res['log2FoldChange'].abs() >= fc_thresh)

    n_degs = mask.sum()
    n_up = (mask & (res['log2FoldChange'] > 0)).sum()
    n_down = (mask & (res['log2FoldChange'] < 0)).sum()

    # Core gene survival
    core_survived = []
    for cg in CORE_GENES:
        match = res[res['symbol'].str.upper() == cg.upper()]
        if len(match) > 0:
            row = match.iloc[0]
            if mask[match.index[0]]:
                core_survived.append(cg)

    threshold_results.append({
        'criterion': label,
        'fc_threshold': fc_thresh,
        'padj_threshold': p_thresh,
        'n_DEGs': n_degs,
        'n_up': n_up,
        'n_down': n_down,
        'pct_of_expressed': n_degs / len(desq2_res) * 100,
        'core_genes_retained': len(core_survived),
        'core_genes_list': ', '.join(core_survived),
    })
    print(f"  {label}: {n_degs} DEGs ({n_up} up, {n_down} down), "
          f"{len(core_survived)}/{len(CORE_GENES)} core genes retained")

thresh_df = pd.DataFrame(threshold_results)
thresh_df.to_csv(OUT_DIR_TABLES / "SuppTable_FDR_Threshold_Sensitivity.csv", index=False)

# ============================================================
# STEP 2: Label-shuffling permutation test
# ============================================================
print(f"\n[3/5] Label-shuffling permutation (n={N_PERMS})...")
rng = np.random.RandomState(SEED)

# Use Sham vs IR 6h samples only
sub_cols = sham_cols + ir6h_cols
sub_expr = expr[sub_cols].values  # genes x samples (19991, 6)
true_labels = np.array([0]*3 + [1]*3)  # 0=Sham, 1=IR_6h

# Real t-test p-values
real_pvals = np.array([
    ttest_ind(sub_expr[i, :3], sub_expr[i, 3:], equal_var=False)[1]
    for i in range(sub_expr.shape[0])
])

real_sig = (real_pvals < 0.05).sum()
print(f"  Real data: {real_sig} genes with P<0.05 (t-test, unadjusted)")

# Permutations
perm_sig_counts = []
perm_pval_matrix = np.zeros((sub_expr.shape[0], N_PERMS))

for pidx in range(N_PERMS):
    if (pidx + 1) % 20 == 0:
        print(f"  Permutation {pidx+1}/{N_PERMS}...")
    shuffled = rng.permutation(true_labels)
    # Welch's t-test per gene
    pvals = np.array([
        ttest_ind(sub_expr[i, shuffled==0], sub_expr[i, shuffled==1], equal_var=False)[1]
        for i in range(sub_expr.shape[0])
    ])
    perm_pval_matrix[:, pidx] = pvals
    perm_sig_counts.append((pvals < 0.05).sum())

perm_sig_mean = np.mean(perm_sig_counts)
perm_sig_std = np.std(perm_sig_counts)

# Empirical FDR (vectorized, fast)
# Sample ~2000 points for the FDR curve to avoid 40B comparisons
real_sorted = np.sort(real_pvals)
n_sample = min(2000, len(real_sorted))
sample_idx = np.unique(np.linspace(0, len(real_sorted)-1, n_sample, dtype=int))
sample_pvals = real_sorted[sample_idx]
sample_ranks = sample_idx + 1  # 1-based rank

# Pre-compute null counts in chunks to limit memory
CHUNK = 500
null_counts = np.zeros(len(sample_pvals))
for start in range(0, len(sample_pvals), CHUNK):
    end = min(start + CHUNK, len(sample_pvals))
    chunk_pvals = sample_pvals[start:end][:, np.newaxis, np.newaxis]
    below = perm_pval_matrix[np.newaxis, :, :] < chunk_pvals
    null_counts[start:end] = np.mean(np.sum(below, axis=1), axis=1)

empirical_fdr = np.minimum(null_counts / sample_ranks, 1.0)

print(f"  Null distribution: {perm_sig_mean:.0f} ± {perm_sig_std:.0f} genes (mean ± SD)")
print(f"  Real significant: {real_sig} genes")
# Empirical FDR at P<0.05
idx_005 = np.searchsorted(real_sorted, 0.05)
if idx_005 < len(real_sorted):
    fdr_at_005 = float(np.interp(0.05, sample_pvals, empirical_fdr))
    print(f"  Empirical FDR at P<0.05: {fdr_at_005:.4f}")
else:
    fdr_at_005 = float('nan')
    print(f"  Empirical FDR at P<0.05: N/A (no P<0.05 genes)")

# ============================================================
# STEP 3: Generate figures
# ============================================================
print("\n[4/5] Generating figures...")

fig, axes = plt.subplots(2, 2, figsize=(14, 12))

# (A) Null distribution vs real
ax = axes[0, 0]
ax.hist(perm_sig_counts, bins=30, color='#4DBBD5', edgecolor='white', alpha=0.8,
        label=f'Null (n={N_PERMS} perm)')
ax.axvline(x=real_sig, color='#E64B35', linewidth=2.5, linestyle='--',
           label=f'Real: {real_sig} genes')
ax.axvline(x=perm_sig_mean, color='grey', linewidth=1.5, linestyle=':',
           label=f'Null mean: {perm_sig_mean:.0f} genes')
ax.set_xlabel('Number of DEGs (P<0.05)', fontsize=12)
ax.set_ylabel('Frequency', fontsize=12)
ax.set_title('A. Permutation Null vs Observed', fontsize=13, fontweight='bold')
ax.legend(fontsize=9)

# (B) Empirical FDR curve
ax = axes[0, 1]
below_100 = sample_pvals < 0.10
ax.plot(sample_pvals[below_100], empirical_fdr[below_100], '-', color='#E64B35', linewidth=2)
ax.axhline(y=0.05, color='grey', linestyle='--', linewidth=1, label='FDR = 0.05')
ax.axhline(y=0.01, color='grey', linestyle=':', linewidth=1, label='FDR = 0.01')
ax.set_xlabel('Nominal P-value', fontsize=12)
ax.set_ylabel('Empirical FDR', fontsize=12)
ax.set_title('B. Empirical FDR vs Nominal P-value', fontsize=13, fontweight='bold')
ax.legend(fontsize=9)
ax.grid(alpha=0.3)

# (C) Threshold sensitivity: DEG counts
ax = axes[1, 0]
labels = [r['criterion'].split('(')[0].strip() for r in threshold_results]
counts = [r['n_DEGs'] for r in threshold_results]
colors = ['#E64B35' if 'padj<0.05' in r['criterion'] else '#4DBBD5' for r in threshold_results]
bars = ax.barh(range(len(labels)), counts, color=colors, edgecolor='black', linewidth=0.5)
for bar, count in zip(bars, counts):
    ax.text(bar.get_width() + 50, bar.get_y() + bar.get_height()/2,
            str(count), va='center', fontsize=9, fontweight='bold')
ax.set_yticks(range(len(labels)))
ax.set_yticklabels(labels, fontsize=9)
ax.set_xlabel('Number of DEGs', fontsize=12)
ax.set_title('C. DEG Count by Threshold', fontsize=13, fontweight='bold')
ax.grid(axis='x', alpha=0.3)

# (D) Core gene robustness at strict threshold
ax = axes[1, 1]
strict = desq2_res.copy()
strict_mask = strict['padj'].notna() & (strict['padj'] < 0.01) & (strict['log2FoldChange'].abs() >= 0.5)
core_data = []
for cg in CORE_GENES:
    match = strict[strict['symbol'].str.upper() == cg.upper()]
    if len(match) > 0:
        row = match.iloc[0]
        survived = strict_mask[match.index[0]]
        core_data.append({
            'gene': cg,
            'log2FC': row['log2FoldChange'],
            'padj': row['padj'],
            'survives_strict': survived,
        })

cd_df = pd.DataFrame(core_data)
colors_bar = ['#E64B35' if s else '#AAAAAA' for s in cd_df['survives_strict']]
ax.barh(range(len(cd_df)), cd_df['log2FC'], color=colors_bar, edgecolor='black', linewidth=0.5)
ax.axvline(x=0.5, color='grey', linestyle='--', linewidth=1, alpha=0.5)
ax.axvline(x=-0.5, color='grey', linestyle='--', linewidth=1, alpha=0.5)
ax.axvline(x=0, color='black', linewidth=0.5)
ax.set_yticks(range(len(cd_df)))
ax.set_yticklabels(cd_df['gene'], fontsize=9)
ax.set_xlabel('log2 Fold Change (Sham vs IR 6h)', fontsize=12)
ax.set_title(f'D. Core Genes at Strict Threshold\n(padj<0.01, |log2FC|>=0.5) — '
             f'{cd_df["survives_strict"].sum()}/{len(cd_df)} retain significance',
             fontsize=13, fontweight='bold')
ax.grid(axis='x', alpha=0.3)

plt.tight_layout()
fig.savefig(OUT_DIR_FIGS / "FDR_permutation_calibration.png", dpi=300, bbox_inches='tight')
plt.close()
print("Saved: FDR_permutation_calibration.png")

# ============================================================
# STEP 4: Export results table
# ============================================================
print("\n[5/5] Exporting results...")

# Permutation summary
perm_summary = {
    'analysis': 'Label-shuffling permutation FDR calibration',
    'dataset': 'GSE193997 (Sham n=3 vs IR 6h n=3)',
    'method': "Welch's t-test per gene",
    'n_permutations': N_PERMS,
    'n_genes_tested': sub_expr.shape[0],
    'real_sig_P0.05': int(real_sig),
    'null_mean_sig': float(perm_sig_mean),
    'null_std_sig': float(perm_sig_std),
    'fold_enrichment': float(real_sig / perm_sig_mean) if perm_sig_mean > 0 else float('inf'),
    'empirical_fdr_P0.05': fdr_at_005,
    'reference': 'Li et al. (2022) Genome Biology 23:79',
}
pd.DataFrame([perm_summary]).to_csv(OUT_DIR_TABLES / "SuppTable_Permutation_FDR_Summary.csv", index=False)

# Core gene survival at each threshold
core_survival = []
for cg in CORE_GENES:
    match = desq2_res[desq2_res['symbol'].str.upper() == cg.upper()]
    if len(match) > 0:
        row = match.iloc[0]
        entry = {'gene': cg, 'log2FC': row['log2FoldChange'], 'padj': row['padj']}
        for label, fc_thresh, p_thresh in thresholds:
            survived = (not pd.isna(row['padj']) and row['padj'] < p_thresh and
                       (fc_thresh is None or abs(row['log2FoldChange']) >= fc_thresh))
            entry[label] = survived
        core_survival.append(entry)

pd.DataFrame(core_survival).to_csv(OUT_DIR_TABLES / "SuppTable_CoreGene_Threshold_Survival.csv", index=False)

# ============================================================
# Summary for manuscript
# ============================================================
print(f"\n{'='*70}")
print("KEY FINDINGS FOR MANUSCRIPT")
print(f"{'='*70}")
print(f"1. Stricter threshold (|log2FC|>=0.5, padj<0.01):")
strict_n = threshold_results[4]['n_DEGs']
print(f"   DEGs reduce from 6,777 to {strict_n} ({strict_n/6777*100:.1f}% of original)")
print(f"   Core genes retained: {threshold_results[4]['core_genes_retained']}/{len(CORE_GENES)}")
print(f"2. Permutation null: {perm_sig_mean:.0f} ± {perm_sig_std:.0f} genes at P<0.05 by chance")
print(f"   Observed: {real_sig} genes → {real_sig/perm_sig_mean:.1f}-fold enrichment over null")
print(f"3. Discussion text suggestion:")
print(f"   'With n=3 per group, DESeq2's empirical Bayes dispersion estimation is")
print(f"   maximally dependent on the prior. To mitigate potential FDR inflation, we")
print(f"   (i) applied apeglm LFC shrinkage, (ii) confirmed key findings in an")
print(f"   independent validation dataset (GSE307385), and (iii) verified that")
print(f"   {threshold_results[4]['core_genes_retained']}/{len(CORE_GENES)} core network genes")
print(f"   retain significance at a stricter threshold (padj<0.01, |log2FC|>=0.5).'")
print(f"\nDone!")
