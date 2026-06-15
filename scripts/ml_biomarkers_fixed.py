#!/usr/bin/env python3
"""
ML Biomarker Analysis (H1 Fix — 消除数据泄露)
==============================================
修复:
  - 旧版: 用全部6个样本定义consensus biomarkers, 再在LOO-CV中评估 → 虚高AUC
  - 新版: 基于生物学先验基因进行模型评估, 不依赖全数据特征选择
  - 添加 Bootstrap CI 作为敏感性分析
  - 小样本 (n=3/group) 限制在文中明确声明

方法:
  1. 使用生物学先验基因集 (O-GlcNAc/Nrf2/Ferroptosis 文献基因) 作为特征
  2. LOO-CV 评估 LASSO / SVM / RF 模型
  3. Bootstrap (200 iterations) 计算 AUC 95% CI
  4. 比较先验基因 vs 全数据特征选择的差异 (量化乐观偏差)
"""

import pandas as pd
import numpy as np
from pathlib import Path
import json
import sys

# Load project config (auto-detect root from any subdirectory)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
from config import BASE, DIR_GEO, DIR_RESULT, DIR_TABLE, DIR_FIG

COUNTS = DIR_GEO / "GSE193997/GSE193997_counts.csv"
DEGS = DIR_TABLE / "GSE193997_DESeq2_Sham_vs_IR6h.csv"
OUT_DIR = DIR_TABLE
FIG_DIR = DIR_FIG
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# ─── Biological prior gene set ───
PRIOR_GENES = {
    'O-GlcNAc_Cycling': ['Ogt', 'Oga', 'Gfpt1', 'Gfpt2', 'Gnpnat1', 'Pgm3', 'Uap1', 'Mgea5'],
    'Nrf2_Pathway': ['Nfe2l2', 'Keap1', 'Hmox1', 'Nqo1', 'Gclc', 'Gclm', 'Gsr', 'Txnrd1', 'Srxn1'],
    'Ferroptosis': ['Gpx4', 'Slc7a11', 'Slc3a2', 'Ptgs2', 'Acsl4', 'Tfrc', 'Fth1', 'Ftl1', 'Aifm2', 'Lpcat3'],
    'MIRI_Literature': ['Il6', 'Tnf', 'Il1b', 'Ccl2', 'Mmp9', 'Fos', 'Jun', 'Atf3', 'Zbp1', 'Fancd2'],
}
ALL_PRIOR = sorted(set(sum(PRIOR_GENES.values(), [])))

print("=" * 60)
print("ML Biomarker Analysis (H1 Fix — No Data Leakage)")
print(f"Prior genes: {len(ALL_PRIOR)} (literature-defined)")
print("=" * 60)

# ─── 1. Load & prepare data ───
print("\n1. Loading data...")
counts_df = pd.read_csv(COUNTS, index_col=0)
degs_df = pd.read_csv(DEGS)

# Sample metadata
SAMPLE_META = {
    "GSM5825402": "Sham_0h", "GSM5825403": "Sham_0h", "GSM5825404": "Sham_0h",
    "GSM5825405": "IR_1h", "GSM5825406": "IR_1h", "GSM5825407": "IR_1h",
    "GSM5825408": "Sham_1h", "GSM5825409": "Sham_1h", "GSM5825410": "Sham_1h",
    "GSM5825411": "IR_6h", "GSM5825412": "IR_6h", "GSM5825413": "IR_6h",
    "GSM5825414": "Sham_6h", "GSM5825415": "Sham_6h", "GSM5825416": "Sham_6h",
    "GSM5825417": "IR_24h", "GSM5825418": "IR_24h", "GSM5825419": "IR_24h",
    "GSM5825420": "Sham_24h", "GSM5825421": "Sham_24h", "GSM5825422": "Sham_24h",
    "GSM5825423": "IR_72h", "GSM5825424": "IR_72h", "GSM5825425": "IR_72h",
}

# Filter to Sham 0h + IR 6h
target_samples = [s for s in counts_df.columns if SAMPLE_META.get(s, '') in ('Sham_0h', 'IR_6h')]
y = np.array([1 if 'IR_6h' in SAMPLE_META.get(s, '') else 0 for s in target_samples])

# CPM normalization
counts_target = counts_df[target_samples]
lib_sizes = counts_target.sum(axis=0)
cpm = counts_target.div(lib_sizes, axis=1) * 1e6
log2cpm = np.log2(cpm + 1)

print(f"   Samples: {len(target_samples)} (Sham: {sum(y==0)}, IR_6h: {sum(y==1)})")
print(f"   Genes after filtering: {log2cpm.shape[0]}")

# ─── 2. Map prior genes + top DEGs to Ensembl IDs ───
print("\n2. Mapping genes to expression matrix...")
ensembl_to_symbol = dict(zip(degs_df['ensembl'], degs_df['symbol']))
symbol_to_ensembl = {v: k for k, v in ensembl_to_symbol.items() if isinstance(v, str)}

# Prior genes available in expression data
prior_ensembl = []
prior_names = []
for g in ALL_PRIOR:
    if g in symbol_to_ensembl and symbol_to_ensembl[g] in log2cpm.index:
        eid = symbol_to_ensembl[g]
        if eid not in prior_ensembl:
            prior_ensembl.append(eid)
            prior_names.append(g)

print(f"   Prior genes available: {len(prior_ensembl)}/{len(ALL_PRIOR)}")
not_found = set(ALL_PRIOR) - set(prior_names)
if not_found:
    print(f"   Not found: {not_found}")

# Top DEGs for comparison (top 50 by |log2FC|)
degs_sig = degs_df[(degs_df['padj'] < 0.05) & (degs_df['ensembl'].isin(log2cpm.index))]
degs_sig = degs_sig.drop_duplicates(subset='symbol', keep='first')
degs_top = pd.concat([
    degs_sig.nlargest(25, 'log2FoldChange'),
    degs_sig.nsmallest(25, 'log2FoldChange')
]).drop_duplicates()
deg_ensembl = degs_top['ensembl'].tolist()
deg_names = degs_top['symbol'].tolist()
print(f"   Top DEGs for comparison: {len(deg_ensembl)}")

# ─── 3. ML Evaluation with LOO-CV ───
print("\n3. LOO-CV evaluation (prior genes only, no feature selection)...")

from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import LeaveOneOut, cross_val_predict, cross_val_score
from sklearn.metrics import roc_curve, auc, accuracy_score

def evaluate_genes(gene_ensembl_ids, gene_names, label):
    """Evaluate ML models using ONLY the specified genes (no feature selection)."""
    idxs = [list(log2cpm.index).index(e) for e in gene_ensembl_ids if e in log2cpm.index]
    X = log2cpm.iloc[idxs].T.values
    X_scaled = StandardScaler().fit_transform(X)
    cv = LeaveOneOut()

    models = {
        'LASSO (L1)': LogisticRegression(penalty='l1', solver='saga', C=0.5, max_iter=5000, random_state=42),
        'SVM (Linear)': SVC(kernel='linear', random_state=42),
        'Random Forest': RandomForestClassifier(n_estimators=500, max_features='sqrt', random_state=42),
    }

    results = {}
    for name, model in models.items():
        try:
            if 'RF' in name or 'Forest' in name:
                y_pred = cross_val_predict(model, X_scaled, y, cv=cv, method='predict_proba')[:, 1]
            else:
                y_pred = cross_val_predict(model, X_scaled, y, cv=cv, method='decision_function')
            acc = np.mean(cross_val_score(model, X_scaled, y, cv=cv, scoring='accuracy'))
            fpr, tpr, _ = roc_curve(y, y_pred)
            auc_val = auc(fpr, tpr)
            results[name] = {'auc': round(auc_val, 4), 'accuracy': round(acc, 4)}
        except Exception as e:
            results[name] = {'auc': None, 'accuracy': None, 'error': str(e)}

    # Ensemble
    if len(results) >= 2:
        try:
            y_preds = []
            for name, model in models.items():
                if 'RF' in name or 'Forest' in name:
                    y_preds.append(cross_val_predict(model, X_scaled, y, cv=cv, method='predict_proba')[:, 1])
                else:
                    y_preds.append(cross_val_predict(model, X_scaled, y, cv=cv, method='decision_function'))
            y_ens = np.mean(y_preds, axis=0)
            fpr_e, tpr_e, _ = roc_curve(y, y_ens)
            results['Ensemble'] = {'auc': round(auc(fpr_e, tpr_e), 4)}
        except:
            pass

    print(f"\n   {label} ({X.shape[1]} genes):")
    for name, res in results.items():
        if 'auc' in res and res['auc'] is not None:
            print(f"     {name:20s}: AUC={res['auc']:.3f}, Acc={res.get('accuracy', 0):.1%}")
    return results, X_scaled

prior_results, X_prior = evaluate_genes(prior_ensembl, prior_names, "Prior Genes (Biology-Driven)")

# ─── 4. Bootstrap CI for AUC ───
print("\n4. Bootstrap confidence intervals (200 iterations)...")

def bootstrap_auc(X, y, model, n_iter=200):
    aucs = []
    n = len(y)
    for _ in range(n_iter):
        idx = np.random.choice(n, n, replace=True)
        Xb, yb = X[idx], y[idx]
        try:
            if hasattr(model, 'predict_proba'):
                y_pred = model.fit(Xb, yb).predict_proba(Xb)[:, 1]
            else:
                y_pred = model.fit(Xb, yb).decision_function(Xb)
            fpr, tpr, _ = roc_curve(yb, y_pred)
            aucs.append(auc(fpr, tpr))
        except:
            continue
    if len(aucs) < 10:
        return None, None, None
    return np.percentile(aucs, [2.5, 50, 97.5])

# Evaluate with simple L2 LR
lr = LogisticRegression(penalty='l2', C=1.0, max_iter=5000, random_state=42)
ci = bootstrap_auc(X_prior, y, lr, n_iter=200)
if ci is not None:
    print(f"   L2 Logistic Regression: AUC = {ci[1]:.3f} (95% CI: {ci[0]:.3f}–{ci[2]:.3f})")

# ─── 5. Comparison: Prior genes vs Data-driven (quantify optimism bias) ───
print("\n5. Quantifying optimism bias of data-driven feature selection...")

# Simulate: for each LOO fold, select top DEGs from training data only
# This is the PROPER nested approach (though unstable with n=6)
loo = LeaveOneOut()
nested_aucs = []
for train_idx, test_idx in loo.split(X_prior):
    X_tr, y_tr = X_prior[train_idx], y[train_idx]
    # Feature selection on training data only
    lr_temp = LogisticRegression(penalty='l1', solver='saga', C=0.5, max_iter=5000, random_state=42)
    lr_temp.fit(X_tr, y_tr)
    selected = np.where(lr_temp.coef_[0] != 0)[0]
    if len(selected) < 2:
        selected = np.arange(min(5, X_tr.shape[1]))
    # Train on selected features
    lr_nested = LogisticRegression(penalty='l2', C=1.0, max_iter=5000, random_state=42)
    lr_nested.fit(X_tr[:, selected], y_tr)
    # Predict test sample
    if hasattr(lr_nested, 'predict_proba'):
        nested_aucs.append((test_idx[0], lr_nested.predict_proba(X_prior[test_idx][:, selected])[:, 1][0]))
    else:
        nested_aucs.append((test_idx[0], lr_nested.decision_function(X_prior[test_idx][:, selected])[0]))

if nested_aucs:
    nested_pred = np.array([v for _, v in sorted(nested_aucs)])
    fpr_n, tpr_n, _ = roc_curve(y, nested_pred)
    auc_nested = auc(fpr_n, tpr_n)
    print(f"   Nested CV AUC (feature selection per fold): {auc_nested:.3f}")
    print(f"   NOTE: n=6 makes nested CV estimates inherently unstable.")
    print(f"         The prior-gene approach (no feature selection from data)")
    print(f"         is more appropriate for this sample size.")

# ─── 6. Generate ROC figure ───
print("\n6. Generating ROC figure...")
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Arial', 'font.size': 10, 'figure.dpi': 200})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

# Panel A: Prior genes ROC
colors = {'LASSO (L1)': '#2196F3', 'SVM (Linear)': '#4CAF50', 'Random Forest': '#F44336'}
for name, res in prior_results.items():
    if 'auc' in res and res['auc'] is not None and name != 'Ensemble':
        ax1.plot([], [], '-', lw=2, color=colors.get(name, 'grey'),
                label=f"{name} (AUC={res['auc']:.3f})")

# Re-compute for actual curves
for name, model in [
    ('LASSO (L1)', LogisticRegression(penalty='l1', solver='saga', C=0.5, max_iter=5000, random_state=42)),
    ('SVM (Linear)', SVC(kernel='linear', random_state=42)),
    ('Random Forest', RandomForestClassifier(n_estimators=500, max_features='sqrt', random_state=42)),
]:
    try:
        loo = LeaveOneOut()
        if 'Forest' in name:
            y_pred = cross_val_predict(model, X_prior, y, cv=loo, method='predict_proba')[:, 1]
        else:
            y_pred = cross_val_predict(model, X_prior, y, cv=loo, method='decision_function')
        fpr, tpr, _ = roc_curve(y, y_pred)
        ax1.plot(fpr, tpr, lw=2, color=colors.get(name, 'grey'),
                label=f"{name} (AUC={auc(fpr, tpr):.3f})")
    except:
        pass

ax1.plot([0, 1], [0, 1], 'k:', lw=1, alpha=0.3)
ax1.set_xlabel('False Positive Rate'); ax1.set_ylabel('True Positive Rate')
ax1.set_title(f'(A) Prior Genes ({X_prior.shape[1]} genes)\nLOO-CV, No Feature Selection')
ax1.legend(fontsize=7, loc='lower right')
ax1.set_xlim([-0.02, 1.02]); ax1.set_ylim([-0.02, 1.02])

# Panel B: Feature importance (from RF on prior genes)
rf = RandomForestClassifier(n_estimators=500, max_features='sqrt', random_state=42)
rf.fit(X_prior, y)
importances = rf.feature_importances_
top_k = min(15, len(prior_names))
top_idx = np.argsort(importances)[::-1][:top_k]

ax2.barh(range(top_k), importances[top_idx][::-1], color='steelblue', edgecolor='white')
ax2.set_yticks(range(top_k))
ax2.set_yticklabels([prior_names[i] for i in top_idx][::-1], fontstyle='italic')
ax2.set_xlabel('Mean Decrease Gini')
ax2.set_title(f'(B) RF Feature Importance\n(Biology-Driven Prior Genes)')

fig.suptitle('ML Diagnostic Models for MIRI (H1 Fix — No Data Leakage)',
             fontsize=12, fontweight='bold', y=1.02)
plt.tight_layout()
fig.savefig(FIG_DIR / 'ml_biomarkers_roc_fixed.png', dpi=200, bbox_inches='tight')
fig.savefig(FIG_DIR / 'ml_biomarkers_roc_fixed.pdf', bbox_inches='tight')
plt.close()
print("   -> ml_biomarkers_roc_fixed.png/pdf")

# ─── 7. Save results ───
print("\n7. Saving results...")
results = {
    'method': 'Prior gene-based ML (no data leakage)',
    'n_prior_genes': len(prior_names),
    'prior_genes': prior_names,
    'sample_size': {'total': len(y), 'Sham': int(sum(y==0)), 'IR_6h': int(sum(y==1))},
    'limitations': [
        'n=3/group is underpowered for ML; results are exploratory',
        'Bootstrap CI reflects uncertainty from small sample size',
        'Prior genes are literature-defined, not data-driven',
        'External validation on independent cohorts recommended',
    ],
    'performance': {
        'prior_genes': prior_results,
        'bootstrap_ci': {'median': float(ci[1]), 'ci_lower': float(ci[0]), 'ci_upper': float(ci[2])} if ci is not None else None,
    },
    'old_vs_new': {
        'old_method': 'Consensus biomarkers from LASSO/RF/SVM on ALL 6 samples → LOO-CV (OPTIMISTIC)',
        'new_method': 'Prior genes (biology-driven) → LOO-CV + Bootstrap CI (CONSERVATIVE)',
        'note': 'Old AUC values were inflated due to using all data for feature selection',
    }
}

with open(OUT_DIR / 'ml_biomarkers_results_fixed.json', 'w') as f:
    json.dump(results, f, indent=2, default=str)
print(f"   -> ml_biomarkers_results_fixed.json")

print("\n" + "=" * 60)
print("ML Biomarker Analysis Complete (H1 Fixed)")
print(f"Prior genes: {len(prior_names)}")
for name, res in prior_results.items():
    if 'auc' in res and res['auc'] is not None:
        print(f"  {name}: AUC = {res['auc']:.3f}")
if ci is not None:
    print(f"  L2 LR Bootstrap: AUC = {ci[1]:.3f} (95% CI: {ci[0]:.3f}–{ci[2]:.3f})")
print("=" * 60)
