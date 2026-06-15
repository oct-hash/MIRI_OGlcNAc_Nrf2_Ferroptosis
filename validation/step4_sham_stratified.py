# Step 4: GSE240848 Sham-stratified analysis
# Extract 16 target genes from sparse matrix, aggregate by condition

import gzip
import numpy as np
import pandas as pd
from collections import defaultdict

# 1. Load gene list and get target gene indices
with gzip.open('GSE240848_features.tsv.gz', 'rt') as f:
    genes = [l.strip().split('\t')[1] for l in f.readlines()]

target_genes = ['Ogt', 'Oga', 'Nfe2l2', 'Slc7a11', 'Gpx4', 'Hmox1', 'Gclc', 'Gclm',
                'Nqo1', 'Txnrd1', 'Fth1', 'Prdx1', 'Sqstm1', 'Bach1', 'Gsk3a', 'Gsk3b']

# Get gene indices (1-based in MEX format)
gene_to_idx = {}
for i, g in enumerate(genes):
    if g in target_genes:
        gene_to_idx[g] = i + 1  # MEX is 1-based

print(f"Found {len(gene_to_idx)}/{len(target_genes)} target genes")
for g, idx in sorted(gene_to_idx.items()):
    print(f"  {g}: row {idx}")

# 2. Load barcodes and assign condition
with gzip.open('GSE240848_barcodes.tsv.gz', 'rt') as f:
    barcodes = [l.strip() for l in f.readlines()]

# Condition mapping based on barcode suffix
# -1 = Sham, -2 = MI_24h, -3 = MI_1h_R, -4 = MI_6h_R
condition_map = {'1': 'Sham', '2': 'MI_24h', '3': 'MI_1h_R', '4': 'MI_6h_R'}
barcode_conditions = []
for bc in barcodes:
    suff = bc.split('-')[-1] if '-' in bc else 'unknown'
    barcode_conditions.append(condition_map.get(suff, 'Unknown'))

# Count per condition
from collections import Counter
cond_counts = Counter(barcode_conditions)
print(f"\nNuclei per condition:")
for cond, count in sorted(cond_counts.items()):
    print(f"  {cond}: {count}")

# 3. Read matrix and aggregate counts per gene per condition
target_idx_set = set(gene_to_idx.values())

# Initialize accumulators
# gene_counts[condition][gene_symbol] = sum of counts
gene_counts = {cond: {g: 0 for g in target_genes} for cond in cond_counts}
gene_nuclei = {cond: {g: 0 for g in target_genes} for cond in cond_counts}  # nuclei expressing

print(f"\nReading matrix entries...")
count = 0
matched = 0
with gzip.open('GSE240848_matrix.mtx.gz', 'rt') as f:
    for line in f:
        if line.startswith('%'):
            continue
        parts = line.strip().split()
        if len(parts) == 3:
            try:
                gene_idx = int(parts[0])
                bc_idx = int(parts[1]) - 1  # convert to 0-based
                count_val = float(parts[2])
                count += 1

                if gene_idx in target_idx_set:
                    matched += 1
                    # Find gene name
                    gene_name = None
                    for g, idx in gene_to_idx.items():
                        if idx == gene_idx:
                            gene_name = g
                            break

                    if gene_name and bc_idx < len(barcode_conditions):
                        cond = barcode_conditions[bc_idx]
                        gene_counts[cond][gene_name] += count_val
                        if count_val > 0:
                            gene_nuclei[cond][gene_name] += 1

                if count % 10000000 == 0:
                    print(f"  Processed {count//1000000}M entries, matched {matched}")
            except (ValueError, IndexError):
                continue

print(f"Total entries: {count}, Matched: {matched}")

# 4. Compute mean expression per condition and fold changes
print(f"\n{'='*80}")
print(f"GSE240848 Sham-Stratified Expression Analysis")
print(f"{'='*80}")

# Create results table
results = []
for gene in target_genes:
    row = {'gene': gene}
    sham_mean = None
    for cond in ['Sham', 'MI_1h_R', 'MI_6h_R', 'MI_24h']:
        if cond in gene_counts:
            total = gene_counts[cond][gene]
            n_nuclei = cond_counts[cond]
            mean_expr = total / n_nuclei if n_nuclei > 0 else 0
            row[f'{cond}_total'] = total
            row[f'{cond}_mean'] = mean_expr
            row[f'{cond}_positive'] = gene_nuclei[cond][gene]
            if cond == 'Sham':
                sham_mean = mean_expr

    # Compute log2FC for each I/R condition vs Sham
    for cond in ['MI_1h_R', 'MI_6h_R', 'MI_24h']:
        if cond in gene_counts and sham_mean is not None and sham_mean > 0:
            ir_mean = row[f'{cond}_mean']
            fc = ir_mean / sham_mean if sham_mean > 0 else np.nan
            log2fc = np.log2(fc) if fc > 0 else np.nan
            row[f'{cond}_log2FC'] = round(log2fc, 3) if not np.isnan(log2fc) else np.nan
        else:
            row[f'{cond}_log2FC'] = np.nan

    results.append(row)

# Print results
print(f"\n{'Gene':10s} {'Sham_mean':>10s} {'MI_1h_R_log2FC':>15s} {'MI_6h_R_log2FC':>15s} {'MI_24h_log2FC':>15s}")
print("-" * 70)
for r in results:
    sham = f"{r.get('Sham_mean', 0):.4f}"
    fc1 = f"{r.get('MI_1h_R_log2FC', np.nan):+.3f}" if not np.isnan(r.get('MI_1h_R_log2FC', np.nan)) else "N/A"
    fc6 = f"{r.get('MI_6h_R_log2FC', np.nan):+.3f}" if not np.isnan(r.get('MI_6h_R_log2FC', np.nan)) else "N/A"
    fc24 = f"{r.get('MI_24h_log2FC', np.nan):+.3f}" if not np.isnan(r.get('MI_24h_log2FC', np.nan)) else "N/A"
    print(f"{r['gene']:10s} {sham:>10s} {fc1:>15s} {fc6:>15s} {fc24:>15s}")

# 5. Directional concordance with GSE193997
gse193997 = {
    'Ogt': -0.56, 'Oga': -0.44, 'Nfe2l2': 0.53, 'Slc7a11': 4.07,
    'Gpx4': 0.25, 'Hmox1': 4.43, 'Gclc': 0.84, 'Gclm': 0.32,
    'Nqo1': -0.56, 'Txnrd1': 0.54, 'Fth1': 0.10, 'Prdx1': -0.28,
    'Sqstm1': 0.93, 'Bach1': 0.42, 'Gsk3a': -0.26, 'Gsk3b': -0.15
}

print(f"\n{'='*80}")
print(f"Directional Concordance: GSE240848 Sham vs I/R (per-condition)")
print(f"{'='*80}")

for cond in ['MI_1h_R', 'MI_6h_R']:
    concordant = 0
    discordant = 0
    total = 0
    print(f"\n--- {cond} vs Sham ---")
    for r in results:
        gene = r['gene']
        if gene in gse193997:
            fc_ref = gse193997[gene]
            fc_cond = r.get(f'{cond}_log2FC', np.nan)
            if not np.isnan(fc_cond) and abs(fc_ref) > 0.1:  # exclude near-zero ref
                dir_ref = 1 if fc_ref > 0 else -1
                dir_cond = 1 if fc_cond > 0 else -1
                if dir_ref == dir_cond:
                    concordant += 1
                    status = '✓'
                else:
                    discordant += 1
                    status = '✗'
                total += 1
                print(f"  {gene:10s}: ref={fc_ref:+.2f}, {cond}={fc_cond:+.3f} {status}")

    if total > 0:
        print(f"  Concordance: {concordant}/{total} ({100*concordant/total:.0f}%)")

# Save
pd.DataFrame(results).to_csv('GSE240848_sham_stratified.csv', index=False)
print(f"\nSaved: GSE240848_sham_stratified.csv")
print("Step 4 complete.")
