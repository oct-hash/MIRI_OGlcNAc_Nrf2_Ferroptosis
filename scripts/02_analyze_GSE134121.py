"""
Re-analyze GSE134121: OGT-Tg / OGA-Tg mouse heart RNA-seq
Validates: "Does O-GlcNAc perturbation alter ferroptosis pathway genes in the heart?"

Paper's hypothesis: OGT(↓) → NRF2 pathway (↓) → ferroptosis (↑)
Prediction: If OGT overexpression is protective, OGT-Tg should show:
  - Increased NRF2 target genes
  - Decreased ferroptosis markers
  - Anti-ferroptosis gene signature

Published in Circulation (2021), PMID: 33593071
"""
import pandas as pd
import numpy as np
from scipy import stats
import os
import json
import io
import sys

# Fix Windows encoding
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

out_dir = r'C:\Users\Asus\Desktop\项目申请\public_validation'
os.makedirs(out_dir, exist_ok=True)

# ============================================================
# 1. Download and load data
# ============================================================
print("=" * 70)
print("GSE134121 RE-ANALYSIS: OGT/OGA Transgenic Mouse Hearts")
print("=" * 70)

import requests
url = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE134nnn/GSE134121/suppl/GSE134121_Heart_FPKM_matrice.xlsx'
r = requests.get(url, timeout=120)
xlsx_path = os.path.join(out_dir, 'GSE134121_FPKM_matrice.xlsx')
with open(xlsx_path, 'wb') as f:
    f.write(r.content)
print(f'Downloaded: {len(r.content):,} bytes')

fpkm = pd.read_excel(xlsx_path)
print(f'Data shape: {fpkm.shape}')
print(f'Columns (first 10): {list(fpkm.columns[:10])}')
print(f'First 3 rows:')
print(fpkm.head(3))

# ============================================================
# 2. Parse sample metadata
# ============================================================
print("\n" + "=" * 70)
print("SAMPLE GROUPING")
print("=" * 70)

# From GEO metadata:
# GSM3937545-7548: OGA_TG (4 samples: 2086_1/2, 2138_1/2)
# GSM3937549-7550: OGA_TG (2 more: 2138_2/3) — wait, need to check
# GSM3937551-7556: OGT_TG (6 samples)
# GSM3937557-7562: OGTxOGA double TG (6 samples)
# GSM3937563-7568: WT (6 samples)

# Actually, let me just download the series matrix for accurate metadata
url2 = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE134nnn/GSE134121/matrix/GSE134121_series_matrix.txt.gz'
r2 = requests.get(url2, timeout=120)
import gzip
matrix_txt = gzip.decompress(r2.content).decode('utf-8')

# Parse sample titles and accessions
sample_map = {}  # gsm_id -> {title, group}
gsm_to_title = {}
title_to_gsm = {}

for line in matrix_txt.split('\n'):
    if line.startswith('!Sample_title'):
        parts = line.split('\t')[1:]
        titles = [p.strip('"') for p in parts]
    if line.startswith('!Sample_geo_accession'):
        parts = line.split('\t')[1:]
        accs = [p.strip('"') for p in parts]

for t, a in zip(titles, accs):
    gsm_to_title[a] = t
    title_to_gsm[t] = a

    # Determine group from title
    if 'OGT_TG_x_OGA_TG' in t or 'OGT x OGA' in t:
        group = 'OGT_x_OGA_DTG'
    elif 'OGT_TG' in t or 'OGT TG' in t:
        group = 'OGT_Tg'
    elif 'OGA_TG' in t or 'OGA TG' in t:
        group = 'OGA_Tg'
    elif 'WT' in t:
        group = 'WT'
    else:
        group = 'Unknown'

    sample_map[a] = {'title': t, 'group': group}
    print(f"  {a}: {t:50s} -> {group}")

# ============================================================
# 3. Map FPKM columns to groups
# ============================================================
print("\n" + "=" * 70)
print("MAPPING FPKM COLUMNS TO GROUPS")
print("=" * 70)

# The FPKM file column names might be gene IDs or sample IDs
# Let's figure out the column structure
first_col = fpkm.columns[0]
print(f"First column name: {first_col}")

# Check if columns are sample IDs or gene info
sample_cols = []
gene_id_col = None
for col in fpkm.columns:
    col_str = str(col).upper()
    if 'GSM' in col_str:
        sample_cols.append(col)
    elif any(x in col_str for x in ['GENE', 'SYMBOL', 'ID', 'ENSEMBL']):
        gene_id_col = col

if not sample_cols:
    # The FPKM matrix might have gene names as first column and sample titles as others
    # Let's check first row
    print("First row values:")
    for i, col in enumerate(fpkm.columns[:6]):
        print(f"  {col}: {fpkm[col].iloc[0]}")

    # Try to identify which columns are samples
    for col in fpkm.columns:
        col_str = str(col)
        # Check if this column name matches any sample title
        for title in titles:
            if title in col_str or col_str in title:
                sample_cols.append(col)
                break

if not sample_cols:
    # Assume all columns except first are samples, and column names are GSM IDs
    sample_cols = [c for c in fpkm.columns if c != fpkm.columns[0]]
    gene_id_col = fpkm.columns[0]

print(f"Gene ID column: {gene_id_col}")
print(f"Sample columns: {len(sample_cols)}")
for sc in sample_cols[:5]:
    print(f"  {sc}")

# Group sample columns
group_cols = {'OGT_Tg': [], 'OGA_Tg': [], 'OGT_x_OGA_DTG': [], 'WT': [], 'Unknown': []}
for sc in sample_cols:
    sc_str = str(sc)
    # Try to match column name to sample group
    matched = False
    for gsm_id, info in sample_map.items():
        if gsm_id in sc_str or info['title'] in sc_str:
            group_cols[info['group']].append(sc)
            matched = True
            break
    if not matched:
        group_cols['Unknown'].append(sc)

for g, cols in group_cols.items():
    if cols:
        print(f"  {g}: {len(cols)} samples - {cols[:3]}...")

# ============================================================
# 4. Extract key gene expression by group
# ============================================================
print("\n" + "=" * 70)
print("KEY GENE EXPRESSION BY GENOTYPE")
print("=" * 70)

# Mouse gene symbols
key_genes_mouse = {
    'Ogt': 'O-GlcNAc transferase',
    'Mgea5': 'O-GlcNAcase (OGA)',
    'Nfe2l2': 'NRF2',
    'Gpx4': 'GPX4',
    'Slc7a11': 'xCT',
    'Hmox1': 'HO-1',
    'Ptgs2': 'COX-2',
}

# Build expression table
# First, set gene symbol as index
if gene_id_col:
    gene_symbols = fpkm[gene_id_col].astype(str).tolist()
else:
    gene_symbols = fpkm.iloc[:, 0].astype(str).tolist()

fpkm_indexed = fpkm.copy()
fpkm_indexed.index = gene_symbols

# For each gene, extract expression across groups
all_groups = ['WT', 'OGT_Tg', 'OGA_Tg', 'OGT_x_OGA_DTG']
results_multi = []

for gene, desc in key_genes_mouse.items():
    # Find gene in index (case-insensitive)
    found = [g for g in gene_symbols if g.upper() == gene.upper()]
    if not found:
        print(f"  {gene:8s}: NOT FOUND")
        continue

    row = fpkm_indexed.loc[found[0]]
    if isinstance(row, pd.DataFrame):
        row = row.iloc[0]

    gene_results = {'gene': gene, 'description': desc}

    for group in all_groups:
        cols = group_cols.get(group, [])
        if cols:
            vals = [float(row[c]) for c in cols]
            gene_results[f'{group}_mean'] = round(np.mean(vals), 3)
            gene_results[f'{group}_sd'] = round(np.std(vals, ddof=1), 3)

    # Key comparisons
    wt_mean = gene_results.get('WT_mean', np.nan)
    ogt_mean = gene_results.get('OGT_Tg_mean', np.nan)
    oga_mean = gene_results.get('OGA_Tg_mean', np.nan)

    results_multi.append(gene_results)

    print(f"  {gene:8s} | WT={wt_mean:8.2f} | OGT-Tg={ogt_mean:8.2f} | OGA-Tg={oga_mean:8.2f} | {desc}")

# ============================================================
# 5. Ferroptosis pathway comparison: OGT-Tg vs WT
# ============================================================
print("\n" + "=" * 70)
print("FERROPTOSIS PATHWAY IN OGT-Tg vs WT")
print("=" * 70)

ferroptosis_markers = {
    'Anti-ferroptosis': ['Gpx4', 'Slc7a11', 'Nfe2l2', 'Fth1', 'Ftl1', 'Aifm2', 'Hspb1', 'Gclc', 'Gclm', 'Nqo1'],
    'Pro-ferroptosis': ['Acsl4', 'Lpcat3', 'Alox5', 'Alox12', 'Alox15', 'Ptgs2', 'Tfrc', 'Ireb2', 'Hmox1'],
}

for category, genes in ferroptosis_markers.items():
    up_count = 0
    down_count = 0
    found_genes = []

    for gene in genes:
        found = [g for g in gene_symbols if g.upper() == gene.upper()]
        if found:
            row = fpkm_indexed.loc[found[0]]
            if isinstance(row, pd.DataFrame):
                row = row.iloc[0]

            wt_cols = group_cols.get('WT', [])
            ogt_cols = group_cols.get('OGT_Tg', [])

            if wt_cols and ogt_cols:
                wt_val = np.mean([float(row[c]) for c in wt_cols])
                ogt_val = np.mean([float(row[c]) for c in ogt_cols])
                fc = ogt_val / wt_val if wt_val > 0.01 else np.nan

                if fc > 1.2:
                    up_count += 1
                elif fc < 0.8:
                    down_count += 1

                found_genes.append({'gene': gene, 'WT': wt_val, 'OGT_Tg': ogt_val, 'FC': fc})

    print(f"\n  {category} ({len(found_genes)}/{len(genes)} found):")
    print(f"    UP in OGT-Tg: {up_count}, DOWN in OGT-Tg: {down_count}")
    for fg in sorted(found_genes, key=lambda x: x['FC'], reverse=True):
        direction = 'UP' if fg['FC'] > 1.2 else 'DOWN' if fg['FC'] < 0.8 else 'NC'
        print(f"    {fg['gene']:8s}: WT={fg['WT']:8.2f} OGT-Tg={fg['OGT_Tg']:8.2f} FC={fg['FC']:.2f} {direction}")

# ============================================================
# 6. Save results
# ============================================================
print("\n" + "=" * 70)
print("SAVING RESULTS")
print("=" * 70)

if results_multi:
    results_df = pd.DataFrame(results_multi)
    results_df.to_csv(os.path.join(out_dir, 'GSE134121_key_genes.csv'), index=False)
    print(f"  Key genes: {out_dir}/GSE134121_key_genes.csv")

print('\n=== GSE134121 analysis complete ===')
