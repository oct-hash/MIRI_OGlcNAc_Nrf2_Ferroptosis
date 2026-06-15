# Step 2 final: GSE281940 concordance analysis
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Load results
res = pd.read_csv('GSE281940_DESeq2_full.csv', index_col=0)
panel = pd.read_csv('GSE281940_22gene_panel.csv')

# GSE193997 reference values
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

print("=== GSE281940 External Validation: 22-Gene Panel ===\n")
print(f"{'Gene':10s} {'GSE193997':>10s} {'GSE281940':>10s} {'padj':>10s} {'Status'}")
print("-" * 75)

results = []
for gene, fc193997 in gse193997.items():
    row = panel[panel['gene'] == gene]
    if len(row) > 0 and not pd.isna(row['log2FC'].values[0]):
        fc281940 = row['log2FC'].values[0]
        padj = row['padj'].values[0]
        pval = row['pvalue'].values[0]
        bm = row['baseMean'].values[0]

        dir193997 = 1 if fc193997 > 0 else (-1 if fc193997 < 0 else 0)
        dir281940 = 1 if fc281940 > 0 else (-1 if fc281940 < 0 else 0)

        if dir193997 == dir281940 and dir193997 != 0:
            status = 'CONCORDANT'
        elif dir193997 == 0 or dir281940 == 0:
            status = 'ZERO'
        else:
            status = 'DISCORDANT'

        results.append({
            'gene': gene, 'GSE193997_log2FC': fc193997,
            'GSE281940_log2FC': round(fc281940, 3),
            'padj': padj, 'pvalue': pval, 'baseMean': bm,
            'status': status
        })
    else:
        results.append({
            'gene': gene, 'GSE193997_log2FC': fc193997,
            'GSE281940_log2FC': np.nan,
            'padj': np.nan, 'pvalue': np.nan, 'baseMean': np.nan,
            'status': 'NOT_DETECTED'
        })

for r in results:
    fc281 = f"{r['GSE281940_log2FC']:+.3f}" if not np.isnan(r['GSE281940_log2FC']) else "N/A"
    padj_str = f"{r['padj']:.2e}" if not (isinstance(r['padj'], float) and np.isnan(r['padj'])) else "N/A"
    print(f"{r['gene']:10s} {r['GSE193997_log2FC']:+10.2f} {fc281:>10s} {padj_str:>10s} {r['status']}")

# Concordance
detected = [r for r in results if not np.isnan(r['GSE281940_log2FC'])]
concordant = sum(1 for r in detected if r['status'] == 'CONCORDANT')
discordant = sum(1 for r in detected if r['status'] == 'DISCORDANT')
not_det = sum(1 for r in results if r['status'] == 'NOT_DETECTED')

print(f"\n--- Concordance Summary ---")
print(f"Genes detected: {len(detected)}/{len(gse193997)}")
print(f"Directional concordance: {concordant}/{concordant+discordant} ({100*concordant/(concordant+discordant):.0f}%)")
print(f"Discordant: {discordant}")
print(f"Not detected: {not_det}")

# Key highlights
print(f"\n--- Key Validation Points ---")
for gene in ['Ogt', 'Nfe2l2', 'Hmox1', 'Slc7a11', 'Gpx4']:
    r = [x for x in results if x['gene'] == gene][0]
    fc = r['GSE281940_log2FC']
    padj = r['padj']
    if not np.isnan(fc):
        sig = "***" if (isinstance(padj, float) and padj < 0.001) else ("**" if padj < 0.01 else ("*" if padj < 0.05 else "NS"))
        print(f"{gene}: log2FC={fc:+.3f}, padj={padj:.2e} [{sig}] -> {r['status']}")
    else:
        print(f"{gene}: NOT DETECTED")

# Generate scatter plot
detected_genes = [r for r in results if not np.isnan(r['GSE281940_log2FC'])]
fig, ax = plt.subplots(figsize=(8, 8))

x = [r['GSE193997_log2FC'] for r in detected_genes]
y = [r['GSE281940_log2FC'] for r in detected_genes]
labels = [r['gene'] for r in detected_genes]
colors = ['#2196F3' if r['status'] == 'CONCORDANT' else '#F44336' for r in detected_genes]

ax.scatter(x, y, c=colors, s=100, alpha=0.85, edgecolors='black', linewidth=0.5)

for i, label in enumerate(labels):
    offset = 10 if y[i] > 0 else -15
    ax.annotate(label, (x[i], y[i]), textcoords="offset points", xytext=(0, offset),
                fontsize=8.5, ha='center', fontweight='bold')

max_val = max(max(abs(np.array(x))), max(abs(np.array(y)))) * 1.3
ax.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
ax.axvline(x=0, color='gray', linestyle='--', alpha=0.5)
ax.plot([-max_val, max_val], [-max_val, max_val], 'k--', alpha=0.3, linewidth=1)
ax.set_xlim(-max_val, max_val)
ax.set_ylim(-max_val, max_val)

q1 = sum(1 for i in range(len(x)) if x[i] > 0 and y[i] > 0)
q2 = sum(1 for i in range(len(x)) if x[i] < 0 and y[i] > 0)
q3 = sum(1 for i in range(len(x)) if x[i] < 0 and y[i] < 0)
q4 = sum(1 for i in range(len(x)) if x[i] > 0 and y[i] < 0)
ax.text(max_val*0.9, max_val*0.9, f'Q1: {q1}', ha='right', fontsize=9, alpha=0.6)
ax.text(-max_val*0.9, max_val*0.9, f'Q2: {q2}', ha='left', fontsize=9, alpha=0.6)
ax.text(-max_val*0.9, -max_val*0.9, f'Q3: {q3}', ha='left', fontsize=9, alpha=0.6)
ax.text(max_val*0.9, -max_val*0.9, f'Q4: {q4}', ha='right', fontsize=9, alpha=0.6)

ax.set_xlabel('GSE193997 log₂ Fold Change\n(Discovery, 6h I/R)', fontsize=12, fontweight='bold')
ax.set_ylabel('GSE281940 log₂ Fold Change\n(Validation, 2h I/R)', fontsize=12, fontweight='bold')
ax.set_title(f'External Validation: GSE281940\nDirectional Concordance: {concordant}/{concordant+discordant} ({100*concordant/(concordant+discordant):.0f}%)',
             fontsize=13, fontweight='bold')

from matplotlib.patches import Patch
legend_elements = [
    Patch(facecolor='#2196F3', label=f'Concordant ({concordant})'),
    Patch(facecolor='#F44336', label=f'Discordant ({discordant})')
]
ax.legend(handles=legend_elements, loc='lower right', fontsize=10)

plt.tight_layout()
plt.savefig('GSE281940_concordance_scatter.png', dpi=150, bbox_inches='tight')
print("\nSaved: GSE281940_concordance_scatter.png")

pd.DataFrame(results).to_csv('GSE281940_validation_results.csv', index=False)
print("Saved: GSE281940_validation_results.csv")
