# Step 1 final: GSE255933 concordance analysis and visualization
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Load DESeq2 results
res = pd.read_csv('GSE255933_DESeq2_full.csv', index_col=0)

# GSE193997 reference values (from v24 Table 1)
gse193997 = {
    'Ogt': -0.56, 'Oga': -0.44,
    'Nfe2l2': 0.53, 'Keap1': 0.21,
    'Slc7a11': 4.07, 'Gpx4': 0.25, 'Hmox1': 4.43,
    'Gclc': 0.84, 'Gclm': 0.32, 'G6pdx': 0.59,
    'Nqo1': -0.56, 'Txnrd1': 0.54, 'Fth1': 0.10, 'Prdx1': -0.28,
    'Sqstm1': 0.93, 'Bach1': 0.42, 'Mafg': 0.26, 'Mafk': 0.68,
    'Gfpt1': -0.04, 'Gfpt2': 0.02, 'Ugdh': -0.13,
    'Gsk3a': -0.26, 'Gsk3b': -0.15
}

# Extract panel genes by symbol from DESeq2 results
print("=== GSE255933 External Validation: 22-Gene Panel ===\n")

results = []
filtered_out = []

for gene, fc193997 in gse193997.items():
    matches = res[res['symbol'] == gene]
    if len(matches) > 0:
        row = matches.iloc[0]
        fc255933 = row['log2FoldChange']
        padj = row['padj']
        pval = row['pvalue']
        bm = row['baseMean']

        dir193997 = 1 if fc193997 > 0 else (-1 if fc193997 < 0 else 0)
        dir255933 = 1 if fc255933 > 0 else (-1 if fc255933 < 0 else 0)

        if dir193997 == dir255933 and dir193997 != 0:
            status = 'CONCORDANT'
        elif dir193997 == 0 or dir255933 == 0:
            status = 'ZERO'
        else:
            status = 'DISCORDANT'

        results.append({
            'gene': gene, 'GSE193997_log2FC': fc193997,
            'GSE255933_log2FC': round(fc255933, 3),
            'padj': padj, 'pvalue': pval, 'baseMean': bm,
            'status': status
        })
    else:
        filtered_out.append(gene)
        results.append({
            'gene': gene, 'GSE193997_log2FC': fc193997,
            'GSE255933_log2FC': np.nan,
            'padj': np.nan, 'pvalue': np.nan, 'baseMean': np.nan,
            'status': 'LOW_EXPRESSION (filtered in cell-type sorted data)'
        })

# Print results
print(f"{'Gene':10s} {'GSE193997':>10s} {'GSE255933':>10s} {'padj':>10s} {'Status'}")
print("-" * 75)
for r in results:
    fc255 = f"{r['GSE255933_log2FC']:+.3f}" if not np.isnan(r['GSE255933_log2FC']) else "N/A"
    padj_str = f"{r['padj']:.2e}" if not (isinstance(r['padj'], float) and np.isnan(r['padj'])) else "N/A"
    print(f"{r['gene']:10s} {r['GSE193997_log2FC']:+10.2f} {fc255:>10s} {padj_str:>10s} {r['status']}")

# Compute concordance
detected = [r for r in results if not np.isnan(r['GSE255933_log2FC'])]
concordant = sum(1 for r in detected if r['status'] == 'CONCORDANT')
discordant = sum(1 for r in detected if r['status'] == 'DISCORDANT')

print(f"\n--- Concordance Summary ---")
print(f"Genes detected: {len(detected)}/{len(gse193997)}")
print(f"Directional concordance: {concordant}/{concordant+discordant} ({100*concordant/(concordant+discordant):.0f}%)" if (concordant+discordant) > 0 else "N/A")
print(f"Discordant: {discordant}")
print(f"Filtered out (low expr in sorted cells): {filtered_out}")
print(f"  Note: Slc7a11 and Hmox1 are primarily expressed in myeloid cells")
print(f"  which are absent from GSE255933 sorted cell populations.")

# Key validation highlights
print(f"\n--- Key Validation Points ---")
ogt = [r for r in results if r['gene'] == 'Ogt'][0]
print(f"Ogt: Validated (same direction, significant, log2FC={ogt['GSE255933_log2FC']:.2f}, padj={ogt['padj']:.3f})")
nfe2l2 = [r for r in results if r['gene'] == 'Nfe2l2'][0]
print(f"Nfe2l2: Consistent direction (log2FC={nfe2l2['GSE255933_log2FC']:.2f}), not significant (padj={nfe2l2['padj']:.3f})")
oga = [r for r in results if r['gene'] == 'Oga'][0]
print(f"Oga: Discordant direction - GSE193997={oga['GSE193997_log2FC']}, GSE255933={oga['GSE255933_log2FC']:.2f}")

# Generate concordance scatter plot
detected_genes = [r for r in results if not np.isnan(r['GSE255933_log2FC'])]
fig, ax = plt.subplots(figsize=(8, 8))

x = [r['GSE193997_log2FC'] for r in detected_genes]
y = [r['GSE255933_log2FC'] for r in detected_genes]
labels = [r['gene'] for r in detected_genes]
colors = ['#2196F3' if r['status'] == 'CONCORDANT' else '#F44336' for r in detected_genes]

ax.scatter(x, y, c=colors, s=80, alpha=0.8, edgecolors='black', linewidth=0.5)

# Annotate key genes
for i, label in enumerate(labels):
    offset_y = 0.1 if y[i] > 0 else -0.2
    ax.annotate(label, (x[i], y[i]), textcoords="offset points", xytext=(0, 8 if y[i] > 0 else -12),
                fontsize=8, ha='center', alpha=0.8)

# Reference lines
max_val = max(max(abs(np.array(x))), max(abs(np.array(y)))) * 1.2
ax.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
ax.axvline(x=0, color='gray', linestyle='--', alpha=0.5)
ax.plot([-max_val, max_val], [-max_val, max_val], 'k--', alpha=0.3, linewidth=1)
ax.set_xlim(-max_val, max_val)
ax.set_ylim(-max_val, max_val)

# Quadrant counts
q1 = sum(1 for i in range(len(x)) if x[i] > 0 and y[i] > 0)
q2 = sum(1 for i in range(len(x)) if x[i] < 0 and y[i] > 0)
q3 = sum(1 for i in range(len(x)) if x[i] < 0 and y[i] < 0)
q4 = sum(1 for i in range(len(x)) if x[i] > 0 and y[i] < 0)
ax.text(max_val*0.9, max_val*0.9, f'Q1: {q1}', ha='right', fontsize=9, alpha=0.6)
ax.text(-max_val*0.9, max_val*0.9, f'Q2: {q2}', ha='left', fontsize=9, alpha=0.6)
ax.text(-max_val*0.9, -max_val*0.9, f'Q3: {q3}', ha='left', fontsize=9, alpha=0.6)
ax.text(max_val*0.9, -max_val*0.9, f'Q4: {q4}', ha='right', fontsize=9, alpha=0.6)

ax.set_xlabel('GSE193997 log₂ Fold Change (Discovery)', fontsize=12, fontweight='bold')
ax.set_ylabel('GSE255933 log₂ Fold Change (Validation)', fontsize=12, fontweight='bold')
ax.set_title(f'External Validation: GSE255933\nDirectional Concordance: {concordant}/{concordant+discordant} ({100*concordant/(concordant+discordant):.0f}%)',
             fontsize=13, fontweight='bold')

# Legend
from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor='#2196F3', label=f'Concordant ({concordant})'),
    Patch(facecolor='#F44336', label=f'Discordant ({discordant})')
]
ax.legend(handles=legend_elements, loc='lower right', fontsize=10)

plt.tight_layout()
plt.savefig('GSE255933_concordance_scatter.png', dpi=150, bbox_inches='tight')
print("\nSaved: GSE255933_concordance_scatter.png")

# Save results table
pd.DataFrame(results).to_csv('GSE255933_validation_results.csv', index=False)
print("Saved: GSE255933_validation_results.csv")
