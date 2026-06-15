"""
Re-analyze GSE254950: H9C2 H/R RNA-seq
Validates the paper's mRNA findings in an independent in vitro model.

Paper's central hypothesis:
  Ogt↓ → Nfe2l2 pathway altered → Gpx4↓/Slc7a11↓ → ferroptosis (Ptgs2↑, Hmox1↑)

This script checks:
  1. Are the paper's 7 key genes directionally concordant in H9C2 H/R?
  2. Is the full ferroptosis pathway enriched in H/R vs Control?
"""
import pandas as pd
import numpy as np
from scipy import stats
import os
import json

out_dir = r'C:\Users\Asus\Desktop\项目申请\public_validation'
os.makedirs(out_dir, exist_ok=True)

# ============================================================
# 1. Load data
# ============================================================
print("=" * 70)
print("GSE254950 RE-ANALYSIS: H9C2 Hypoxia/Reoxygenation")
print("=" * 70)

gz_path = os.path.join(out_dir, 'GSE254950_FPKM.csv.gz')
fpkm = pd.read_csv(gz_path)
print(f'\nData shape: {fpkm.shape}')
print(f'Columns: {list(fpkm.columns)}')

# The file has: st_gene_id, gene_id, gene_symbol, fpkm_N1A...fpkm_R3A
gene_symbol_col = 'gene_symbol'
sample_cols = ['fpkm_N1A', 'fpkm_N2A', 'fpkm_N3A',   # Control
               'fpkm_R1A', 'fpkm_R2A', 'fpkm_R3A']    # H/R

# ============================================================
# 2. Search for key genes
# ============================================================
print("\n" + "=" * 70)
print("KEY GENE EXPRESSION IN H9C2 H/R")
print("=" * 70)

# Rat gene symbols (case-insensitive search)
key_genes = ['Ogt', 'Oga', 'Nfe2l2', 'Gpx4', 'Slc7a11', 'Hmox1', 'Ptgs2']
gene_descriptions = {
    'Ogt': 'O-GlcNAc transferase',
    'Oga': 'O-GlcNAcase (Mgea5)',
    'Nfe2l2': 'NRF2 transcription factor',
    'Gpx4': 'GPX4 glutathione peroxidase',
    'Slc7a11': 'xCT cystine transporter',
    'Hmox1': 'Heme oxygenase-1 (HO-1)',
    'Ptgs2': 'COX-2 (ferroptosis marker)',
}

results = []
for gene in key_genes:
    # Case-insensitive search in gene_symbol column
    mask = fpkm[gene_symbol_col].str.upper() == gene.upper()
    if mask.sum() == 0:
        # Try contains
        mask = fpkm[gene_symbol_col].str.upper().str.contains(gene.upper(), na=False)

    if mask.sum() > 0:
        row = fpkm[mask].iloc[0]
        ctrl = [float(row['fpkm_N1A']), float(row['fpkm_N2A']), float(row['fpkm_N3A'])]
        hr = [float(row['fpkm_R1A']), float(row['fpkm_R2A']), float(row['fpkm_R3A'])]

        ctrl_mean = np.mean(ctrl)
        hr_mean = np.mean(hr)
        fc = hr_mean / ctrl_mean if ctrl_mean > 0.01 else np.nan
        log2fc = np.log2(fc) if fc and fc > 0 else np.nan

        t_stat, p_val = stats.ttest_ind(ctrl, hr)

        direction = 'UP' if log2fc > 0 else 'DOWN' if log2fc < 0 else 'NC'
        sig = '***' if p_val < 0.001 else '**' if p_val < 0.01 else '*' if p_val < 0.05 else 'ns'

        results.append({
            'gene': gene,
            'description': gene_descriptions[gene],
            'Control_mean': round(ctrl_mean, 3),
            'HR_mean': round(hr_mean, 3),
            'Control_sd': round(np.std(ctrl, ddof=1), 3),
            'HR_sd': round(np.std(hr, ddof=1), 3),
            'log2FC': round(log2fc, 3) if not np.isnan(log2fc) else 'NA',
            'p_value': round(p_val, 5),
            'significance': sig,
            'direction': direction,
        })
        print(f"  {gene:8s} | Ctrl: {ctrl_mean:8.2f} ± {np.std(ctrl, ddof=1):.2f} | "
              f"HR: {hr_mean:8.2f} ± {np.std(hr, ddof=1):.2f} | "
              f"log2FC: {log2fc:+6.2f} | p={p_val:.4f} {sig}")
    else:
        print(f"  {gene:8s} | NOT FOUND in dataset")

results_df = pd.DataFrame(results)

# ============================================================
# 3. Concordance analysis with paper's in vivo findings
# ============================================================
print("\n" + "=" * 70)
print("CONCORDANCE WITH PAPER'S IN VIVO DATA")
print("=" * 70)

# Paper's expected directions from rat MIRI model:
# Ogt↓, Oga↓, Nfe2l2↑ (compensatory), Gpx4↓/NC, Slc7a11↑, Hmox1↑, Ptgs2↑
expected = {
    'Ogt': 'DOWN',      # OGT loss in MIRI
    'Oga': 'DOWN',      # OGA loss in MIRI
    'Nfe2l2': 'UP',     # Compensatory NRF2 induction
    'Gpx4': 'DOWN',     # GPX4 loss → ferroptosis
    'Slc7a11': 'UP',    # Compensatory or altered
    'Hmox1': 'UP',      # NRF2 target, oxidative stress
    'Ptgs2': 'UP',      # Ferroptosis marker
}

concordant = 0
discordant = 0
for _, r in results_df.iterrows():
    gene = r['gene']
    if gene in expected and r['direction'] != 'NC':
        if r['direction'] == expected[gene]:
            concordant += 1
            status = '✓ CONCORDANT'
        else:
            discordant += 1
            status = '✗ DISCORDANT'
        print(f"  {gene:8s}: H9C2={r['direction']:4s} | Paper={expected[gene]:4s} | {status}")

total = concordant + discordant
print(f"\n  Concordance: {concordant}/{total} ({100*concordant/total:.0f}%)")
print(f"  Discordance: {discordant}/{total} ({100*discordant/total:.0f}%)")

# ============================================================
# 4. Ferroptosis pathway gene set analysis
# ============================================================
print("\n" + "=" * 70)
print("FERROPTOSIS PATHWAY ANALYSIS")
print("=" * 70)

# Define ferroptosis-related gene sets (rat symbols)
ferroptosis_genes = {
    'Core_drivers': ['Gpx4', 'Slc7a11', 'Acsl4', 'Lpcat3', 'Alox5', 'Alox12', 'Alox15', 'Tfrc'],
    'Core_suppressors': ['Gpx4', 'Slc7a11', 'Fth1', 'Ftl1', 'Gls2', 'Nfe2l2', 'Hspb1', 'Aifm2'],
    'NRF2_targets': ['Nfe2l2', 'Hmox1', 'Nqo1', 'Gclc', 'Gclm', 'Txnrd1', 'Slc7a11', 'Gpx4', 'Srxn1', 'Prdx1'],
    'Lipid_peroxidation': ['Ptgs2', 'Acsl4', 'Lpcat3', 'Alox5', 'Alox12', 'Alox15', 'Sod1', 'Sod2', 'Cat'],
    'Iron_metabolism': ['Tfrc', 'Fth1', 'Ftl1', 'Fpn1', 'Hamp', 'Hmox1', 'Ireb2'],
}

# Get all genes for differential analysis
all_ctrl = fpkm[['fpkm_N1A', 'fpkm_N2A', 'fpkm_N3A']].mean(axis=1)
all_hr = fpkm[['fpkm_R1A', 'fpkm_R2A', 'fpkm_R3A']].mean(axis=1)
fpkm['log2FC'] = np.log2((all_hr + 0.01) / (all_ctrl + 0.01))

# For each gene set, check enrichment direction
print("\n  Ferroptosis gene set directional analysis:")
for set_name, genes in ferroptosis_genes.items():
    found = []
    for g in genes:
        mask = fpkm[gene_symbol_col].str.upper() == g.upper()
        if mask.sum() > 0:
            fc = fpkm[mask]['log2FC'].values[0]
            found.append({'gene': g, 'log2FC': fc})

    if found:
        up = sum(1 for f in found if f['log2FC'] > 0.5)
        down = sum(1 for f in found if f['log2FC'] < -0.5)
        nc = len(found) - up - down
        mean_fc = np.mean([f['log2FC'] for f in found])
        print(f"  {set_name:20s}: {len(found):2d}/{len(genes):2d} found | "
              f"UP={up} DOWN={down} NC={nc} | mean log2FC={mean_fc:+.2f}")

# ============================================================
# 5. Save detailed results
# ============================================================
print("\n" + "=" * 70)
print("SAVING RESULTS")
print("=" * 70)

# Save key gene results
results_df.to_csv(os.path.join(out_dir, 'GSE254950_key_genes.csv'), index=False)
print(f"  Key genes: {out_dir}/GSE254950_key_genes.csv")

# Save full ferroptosis gene list
ferro_rows = []
all_ferro_genes = set()
for genes in ferroptosis_genes.values():
    all_ferro_genes.update(genes)

for g in sorted(all_ferro_genes):
    mask = fpkm[gene_symbol_col].str.upper() == g.upper()
    if mask.sum() > 0:
        row = fpkm[mask].iloc[0]
        ferro_rows.append({
            'gene': g,
            'gene_id': row['gene_id'],
            'Control_FPKM': round(float(np.mean([row['fpkm_N1A'], row['fpkm_N2A'], row['fpkm_N3A']])), 3),
            'HR_FPKM': round(float(np.mean([row['fpkm_R1A'], row['fpkm_R2A'], row['fpkm_R3A']])), 3),
            'log2FC': round(float(row['log2FC']), 3),
        })

ferro_df = pd.DataFrame(ferro_rows)
ferro_df.to_csv(os.path.join(out_dir, 'GSE254950_ferroptosis_genes.csv'), index=False)
print(f"  Ferroptosis genes: {out_dir}/GSE254950_ferroptosis_genes.csv")

# Save summary
summary = {
    'dataset': 'GSE254950',
    'description': 'H9C2 rat cardiomyocyte hypoxia/reoxygenation RNA-seq',
    'design': '6h hypoxia (1% O2) + 6h reoxygenation vs normoxia control',
    'samples': {'Control': 3, 'H_R': 3},
    'key_findings': results_df.to_dict('records') if len(results_df) > 0 else [],
    'concordance': f'{concordant}/{total} genes concordant with paper findings',
}
with open(os.path.join(out_dir, 'GSE254950_summary.json'), 'w') as f:
    json.dump(summary, f, indent=2, default=str)
print(f"  Summary: {out_dir}/GSE254950_summary.json")

print('\n=== GSE254950 analysis complete ===')
