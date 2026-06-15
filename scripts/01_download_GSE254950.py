"""
Download and analyze GSE254950: H9C2 H/R RNA-seq
Validates the paper's mRNA findings in an independent in vitro model.
"""
import requests
import gzip
import io
import pandas as pd
import numpy as np
import os

out_dir = r'C:\Users\Asus\Desktop\项目申请\public_validation'
os.makedirs(out_dir, exist_ok=True)

# ============================================================
# 1. Download FPKM data
# ============================================================
print("=" * 60)
print("STEP 1: Downloading GSE254950 FPKM data...")
url = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254950/suppl/GSE254950_H9C2_expression_FPKM.csv.gz'
r = requests.get(url, timeout=120)
print(f'  Downloaded: {len(r.content):,} bytes')

# Save raw
gz_path = os.path.join(out_dir, 'GSE254950_FPKM.csv.gz')
with open(gz_path, 'wb') as f:
    f.write(r.content)

# Parse
csv_bytes = gzip.decompress(r.content)
fpkm = pd.read_csv(io.BytesIO(csv_bytes))
print(f'  Shape: {fpkm.shape}')
print(f'  Columns: {list(fpkm.columns[:10])}...')
print(f'  First rows:')
print(fpkm.head(3))

# ============================================================
# 2. Download series matrix for metadata
# ============================================================
print("\n" + "=" * 60)
print("STEP 2: Downloading metadata...")
url2 = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254950/matrix/GSE254950_series_matrix.txt.gz'
r2 = requests.get(url2, timeout=120)
matrix_txt = gzip.decompress(r2.content).decode('utf-8')

# Parse sample info
samples = {}
current_sample = None
for line in matrix_txt.split('\n'):
    if line.startswith('!Sample_title'):
        titles = line.split('\t')[1:]
        titles = [t.strip('"') for t in titles]
    if line.startswith('!Sample_geo_accession'):
        accs = line.split('\t')[1:]
        accs = [a.strip('"') for a in accs]

print(f'  Samples found: {len(titles)}')
for i, (t, a) in enumerate(zip(titles, accs)):
    print(f'    {a}: {t}')

# ============================================================
# 3. Map sample groups
# ============================================================
# From GEO: Con_1/2/3 = Control, HR_1/2/3 = H/R
sample_groups = {}
for t, a in zip(titles, accs):
    if 'Con_' in t:
        sample_groups[a] = 'Control'
    elif 'HR_' in t:
        sample_groups[a] = 'H_R'
    else:
        sample_groups[a] = 'Unknown'

print(f'\n  Group mapping: {sample_groups}')

# ============================================================
# 4. Extract key genes
# ============================================================
print("\n" + "=" * 60)
print("STEP 3: Extracting key gene expression...")

# The paper's 7 key genes (rat symbols)
key_genes_rat = {
    'Ogt': 'O-GlcNAc transferase',
    'Oga': 'O-GlcNAcase',
    'Nfe2l2': 'NRF2 transcription factor',
    'Gpx4': 'Glutathione peroxidase 4',
    'Slc7a11': 'xCT cystine transporter',
    'Hmox1': 'Heme oxygenase 1',
    'Ptgs2': 'COX-2 (ferroptosis marker)',
}

# Check gene ID column
print(f'  First column name: {fpkm.columns[0]}')
print(f'  First 5 gene IDs: {fpkm.iloc[:5, 0].tolist()}')

# Try to find gene symbols - check column names and first column
id_col = fpkm.columns[0]
gene_col = fpkm[id_col].astype(str)

# Find key genes
found_genes = {}
for gene_symbol in key_genes_rat:
    # Try exact match first
    matches = gene_col[gene_col.str.upper() == gene_symbol.upper()]
    if len(matches) == 0:
        # Try contains
        pattern = gene_symbol.upper()
        matches = gene_col[gene_col.str.upper().str.contains(pattern, na=False)]

    if len(matches) > 0:
        idx = matches.index[0]
        found_genes[gene_symbol] = idx
        print(f'  Found {gene_symbol} at index {idx}: {gene_col[idx]}')
    else:
        print(f'  NOT FOUND: {gene_symbol}')

# ============================================================
# 5. Build expression table for key genes
# ============================================================
print("\n" + "=" * 60)
print("STEP 4: Building expression table...")

# Collect expression values
expr_data = []
for gene_symbol, idx in found_genes.items():
    row = fpkm.iloc[idx]
    gene_id = row[id_col]
    row_dict = {'gene': gene_symbol, 'gene_id': gene_id, 'description': key_genes_rat[gene_symbol]}
    for col in fpkm.columns[1:]:
        # Column names might be GSM IDs or sample names
        row_dict[col] = row[col]
    expr_data.append(row_dict)

expr_df = pd.DataFrame(expr_data)
print(f'  Expression table: {expr_df.shape}')
print(expr_df[['gene'] + [c for c in expr_df.columns if c != 'gene'][:6]])

# ============================================================
# 6. Compute group statistics and fold changes
# ============================================================
print("\n" + "=" * 60)
print("STEP 5: Computing group statistics...")

# Map column names to groups
# The FPKM file columns are likely sample titles or GSM IDs
# Let's figure out which columns map to which groups
data_cols = [c for c in fpkm.columns if c != id_col]
print(f'  Data columns: {data_cols}')

# Try to map columns to groups based on sample metadata
control_cols = []
hr_cols = []
for col in data_cols:
    col_str = str(col).upper()
    if 'CON' in col_str or 'CONTROL' in col_str or 'N1' in col_str or 'N2' in col_str or 'N3' in col_str:
        control_cols.append(col)
    elif 'HR' in col_str or 'R1' in col_str or 'R2' in col_str or 'R3' in col_str:
        hr_cols.append(col)

# If column names are GSM IDs, use the metadata mapping
if not control_cols and not hr_cols:
    for col in data_cols:
        col_str = str(col)
        for gsm_id, group in sample_groups.items():
            if gsm_id in col_str:
                if group == 'Control':
                    control_cols.append(col)
                elif group == 'H_R':
                    hr_cols.append(col)
                break

print(f'  Control columns ({len(control_cols)}): {control_cols}')
print(f'  H/R columns ({len(hr_cols)}): {hr_cols}')

# Compute means and FC
if control_cols and hr_cols:
    results = []
    for _, row in expr_df.iterrows():
        gene = row['gene']
        ctrl_vals = [float(row[c]) for c in control_cols]
        hr_vals = [float(row[c]) for c in hr_cols]

        ctrl_mean = np.mean(ctrl_vals)
        hr_mean = np.mean(hr_vals)
        fc = hr_mean / ctrl_mean if ctrl_mean > 0 else np.nan
        log2fc = np.log2(fc) if fc > 0 else np.nan

        # Simple t-test (assuming equal variance for now)
        from scipy import stats
        if len(ctrl_vals) >= 3 and len(hr_vals) >= 3:
            t_stat, p_val = stats.ttest_ind(ctrl_vals, hr_vals)
        else:
            t_stat, p_val = np.nan, np.nan

        results.append({
            'gene': gene,
            'description': key_genes_rat[gene],
            'Control_mean': ctrl_mean,
            'HR_mean': hr_mean,
            'log2FC': log2fc,
            'p_value': p_val,
            'Control_vals': str(ctrl_vals),
            'HR_vals': str(hr_vals),
        })

    results_df = pd.DataFrame(results)
    results_df = results_df.round(4)
    print('\n' + '=' * 60)
    print("RESULTS: H9C2 H/R Gene Expression Changes")
    print('=' * 60)
    for _, r in results_df.iterrows():
        direction = 'UP' if r['log2FC'] > 0 else 'DOWN'
        sig = '*' if r['p_value'] < 0.05 else ''
        print(f"  {r['gene']:12s} | Ctrl={r['Control_mean']:8.2f} | HR={r['HR_mean']:8.2f} | log2FC={r['log2FC']:+6.2f} | p={r['p_value']:.4f} {sig} | {direction}")

    # Save
    results_df.to_csv(os.path.join(out_dir, 'GSE254950_key_genes_results.csv'), index=False)
    print(f'\n  Results saved to: {out_dir}/GSE254950_key_genes_results.csv')
else:
    print('\n  WARNING: Could not map columns to groups!')
    print('  Will try alternative parsing approach...')
    # Save raw data for manual inspection
    expr_df.to_csv(os.path.join(out_dir, 'GSE254950_raw_expression.csv'), index=False)
    print(f'  Raw expression saved to: {out_dir}/GSE254950_raw_expression.csv')

print('\n=== GSE254950 download complete ===')
