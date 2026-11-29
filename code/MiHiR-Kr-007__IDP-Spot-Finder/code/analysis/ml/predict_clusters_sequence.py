import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from sklearn.model_selection import StratifiedKFold, cross_validate, cross_val_predict
from sklearn.metrics import classification_report, confusion_matrix, roc_curve, auc
from sklearn.preprocessing import StandardScaler, label_binarize
from sklearn.inspection import permutation_importance

# Biochemical scale dictionaries
KYTE_DOOLITTLE = {
    'ILE': 4.5, 'VAL': 4.2, 'LEU': 3.8, 'PHE': 2.8, 'CYS': 2.5,
    'MET': 1.9, 'ALA': 1.8, 'GLY': -0.4, 'THR': -0.7, 'SER': -0.8,
    'TRP': -0.9, 'TYR': -1.3, 'PRO': -1.6, 'HIS': -3.2, 'GLU': -3.5,
    'GLN': -3.5, 'ASP': -3.5, 'ASN': -3.5, 'LYS': -3.9, 'ARG': -4.5
}

RESIDUE_MW = {
    'ALA': 89.1, 'ARG': 174.2, 'ASN': 132.1, 'ASP': 133.1, 'CYS': 121.2,
    'GLN': 146.1, 'GLU': 147.1, 'GLY': 75.1, 'HIS': 155.2, 'ILE': 131.2,
    'LEU': 131.2, 'LYS': 146.2, 'MET': 149.2, 'PHE': 165.2, 'PRO': 115.1,
    'SER': 105.1, 'THR': 119.1, 'TRP': 204.2, 'TYR': 181.2, 'VAL': 117.1
}

RESIDUE_CHARGE = {
    'ASP': -1.0, 'GLU': -1.0, 'LYS': 1.0, 'ARG': 1.0, 'HIS': 0.1,
    'ALA': 0.0, 'ASN': 0.0, 'CYS': 0.0, 'GLN': 0.0, 'GLY': 0.0,
    'ILE': 0.0, 'LEU': 0.0, 'MET': 0.0, 'PHE': 0.0, 'PRO': 0.0,
    'SER': 0.0, 'THR': 0.0, 'TRP': 0.0, 'TYR': 0.0, 'VAL': 0.0
}

AROMATIC_SET = {'PHE', 'TYR', 'TRP'}
ALIPHATIC_SET = {'ALA', 'VAL', 'LEU', 'ILE', 'PRO'}
TINY_SET = {'GLY', 'ALA', 'SER'}

CLUSTER_LABELS = {
    0: 'Core Anchor',
    1: 'Structural Highway',
    2: 'Flexible Periphery'
}

def parse_spot(spot_str: str):
    """Parses 'GLY-37 | GLY-38 | VAL-39 | VAL-40' into resnames and resids."""
    tokens = [t.strip() for t in spot_str.split('|')]
    resnames, resids = [], []
    for tok in tokens:
        match = re.match(r'([A-Z]{3})-(\d+)', tok)
        if match:
            resnames.append(match.group(1))
            resids.append(int(match.group(2)))
        else:
            raise ValueError(f"Could not parse token: {tok}")
    return resnames, resids

def extract_features(spot_str: str, seq_len: int = 42) -> dict:
    """Extracts purely sequence-derived & biochemical features for a 4-residue motif."""
    resnames, resids = parse_spot(spot_str)
    sorted_resids = sorted(resids)

    # 1. Sequence distance & locality metrics
    seq_span = sorted_resids[-1] - sorted_resids[0]
    pairwise_dists = [abs(sorted_resids[i] - sorted_resids[j]) 
                      for i in range(len(sorted_resids)) for j in range(i+1, len(sorted_resids))]
    mean_seq_dist = np.mean(pairwise_dists)
    min_seq_dist = np.min(pairwise_dists)
    is_consecutive_block = int(seq_span == (len(resids) - 1))
    mean_chain_pos = np.mean(resids) / seq_len

    # 2. Hydrophobicity (Kyte-Doolittle)
    kd_vals = [KYTE_DOOLITTLE.get(rn, 0.0) for rn in resnames]
    mean_kd = np.mean(kd_vals)
    std_kd = np.std(kd_vals)
    max_kd = np.max(kd_vals)

    # 3. Electrostatics & Charge
    charges = [RESIDUE_CHARGE.get(rn, 0.0) for rn in resnames]
    net_charge = np.sum(charges)
    abs_charge = np.sum(np.abs(charges))

    # 4. Steric & Compositional properties
    mw_vals = [RESIDUE_MW.get(rn, 110.0) for rn in resnames]
    mean_mw = np.mean(mw_vals)
    aromatic_count = sum(1 for rn in resnames if rn in AROMATIC_SET)
    aliphatic_count = sum(1 for rn in resnames if rn in ALIPHATIC_SET)
    tiny_count = sum(1 for rn in resnames if rn in TINY_SET)
    gly_count = sum(1 for rn in resnames if rn == 'GLY')

    return {
        'seq_span': seq_span,
        'mean_seq_dist': mean_seq_dist,
        'min_seq_dist': min_seq_dist,
        'is_consecutive': is_consecutive_block,
        'mean_chain_pos': mean_chain_pos,
        'mean_hydrophobicity': mean_kd,
        'std_hydrophobicity': std_kd,
        'max_hydrophobicity': max_kd,
        'net_charge': net_charge,
        'abs_charge': abs_charge,
        'mean_mw': mean_mw,
        'aromatic_count': aromatic_count,
        'aliphatic_count': aliphatic_count,
        'tiny_count': tiny_count,
        'glycine_count': gly_count
    }

def main():
    input_csv = "outputs/clustering_results/clustered_spots.csv"
    output_dir = "outputs/ml_results"
    os.makedirs(output_dir, exist_ok=True)

    print(f"🔬 Reading clustered spots from {input_csv}...")
    df = pd.read_csv(input_csv)

    print(f"🧬 Extracting sequence & biochemical features for {len(df)} motifs...")
    features_list = [extract_features(s) for s in df['Residues']]
    feat_df = pd.DataFrame(features_list)

    dataset_df = pd.concat([df, feat_df], axis=1)
    dataset_path = os.path.join(output_dir, "sequence_feature_dataset.csv")
    dataset_df.to_csv(dataset_path, index=False)
    print(f"💾 Saved feature-rich dataset to: {dataset_path}")

    # Features and Target
    feature_cols = list(feat_df.columns)
    X = feat_df.values
    y = df['Cluster'].values

    # Model Evaluation via Stratified 5-Fold Cross-Validation
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

    models = {
        'Random Forest': RandomForestClassifier(n_estimators=100, max_depth=4, random_state=42),
        'Gradient Boosting': GradientBoostingClassifier(n_estimators=100, max_depth=3, learning_rate=0.05, random_state=42),
        'Support Vector Machine': SVC(kernel='rbf', C=1.0, probability=True, random_state=42),
        'Logistic Regression': LogisticRegression(max_iter=1000, random_state=42)
    }

    metrics_summary = []
    print("\n⚡ Running 5-Fold Cross-Validation across candidate models...")
    for name, clf in models.items():
        if name in ['Support Vector Machine', 'Logistic Regression']:
            from sklearn.pipeline import make_pipeline
            pipe = make_pipeline(StandardScaler(), clf)
        else:
            pipe = clf

        scores = cross_validate(pipe, X, y, cv=cv, scoring=['accuracy', 'f1_macro', 'precision_macro', 'recall_macro'])
        metrics_summary.append({
            'Model': name,
            'Accuracy': f"{scores['test_accuracy'].mean():.3f} ± {scores['test_accuracy'].std():.3f}",
            'F1 (Macro)': f"{scores['test_f1_macro'].mean():.3f} ± {scores['test_f1_macro'].std():.3f}",
            'Precision (Macro)': f"{scores['test_precision_macro'].mean():.3f} ± {scores['test_precision_macro'].std():.3f}",
            'Recall (Macro)': f"{scores['test_recall_macro'].mean():.3f} ± {scores['test_recall_macro'].std():.3f}",
            'Mean_Accuracy': scores['test_accuracy'].mean()
        })

    summary_df = pd.DataFrame(metrics_summary).sort_values(by='Mean_Accuracy', ascending=False)
    summary_path = os.path.join(output_dir, "model_performance_summary.csv")
    summary_df.to_csv(summary_path, index=False)
    print(summary_df.to_string(index=False))

    # Detailed training on best model (Random Forest)
    best_rf = RandomForestClassifier(n_estimators=150, max_depth=4, random_state=42)
    best_rf.fit(X, y)

    # 1. Feature Importance Plot
    importances = best_rf.feature_importances_
    perm_imp = permutation_importance(best_rf, X, y, n_repeats=20, random_state=42)
    indices = np.argsort(importances)[::-1]

    plt.figure(figsize=(10, 6))
    sns.set_theme(style="whitegrid")
    sns.barplot(
        x=importances[indices],
        y=[feature_cols[i] for i in indices],
        palette="viridis"
    )
    plt.title("Biochemical Feature Importance for Functional Hub Classification\n(Random Forest Gini Impurity)", fontsize=13, fontweight='bold')
    plt.xlabel("Relative Importance")
    plt.ylabel("Sequence-Derived Feature")
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "01_feature_importance.png"), dpi=300)
    plt.close()

    # 2. Confusion Matrix Plot via Cross-Validation
    y_pred_cv = cross_val_predict(best_rf, X, y, cv=cv)
    cm = confusion_matrix(y, y_pred_cv)
    target_names = [CLUSTER_LABELS[i] for i in range(len(CLUSTER_LABELS))]

    plt.figure(figsize=(8, 6))
    sns.heatmap(cm, annot=True, fmt='d', cmap='Blues',
                xticklabels=target_names, yticklabels=target_names,
                cbar=False, annot_kws={'size': 14, 'fontweight': 'bold'})
    plt.title("5-Fold Cross-Validation Confusion Matrix\n(Predicting Hub Roles from Sequence Alone)", fontsize=13, fontweight='bold')
    plt.xlabel("Predicted Functional Role", fontsize=11)
    plt.ylabel("True Functional Role (MD Ground Truth)", fontsize=11)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "02_confusion_matrix.png"), dpi=300)
    plt.close()

    # 3. Decision Boundary / Separation Plot (Top 2 Features)
    top2_idx = indices[:2]
    f1_name, f2_name = feature_cols[top2_idx[0]], feature_cols[top2_idx[1]]

    plt.figure(figsize=(9, 6))
    palette = {0: '#2b5c8f', 1: '#d95f02', 2: '#7570b3'}
    for c_id, color in palette.items():
        subset = dataset_df[dataset_df['Cluster'] == c_id]
        plt.scatter(
            subset[f1_name], subset[f2_name],
            label=CLUSTER_LABELS[c_id],
            color=color, s=90, alpha=0.85, edgecolors='black', linewidth=1.2
        )
    plt.title(f"Cluster Separation via Key Sequence Descriptors:\n{f1_name} vs. {f2_name}", fontsize=13, fontweight='bold')
    plt.xlabel(f"{f1_name.replace('_', ' ').title()}", fontsize=11)
    plt.ylabel(f"{f2_name.replace('_', ' ').title()}", fontsize=11)
    plt.legend(title="Hub Functional Role", frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "03_decision_boundary_features.png"), dpi=300)
    plt.close()

    # 4. Multi-class ROC Curve
    y_bin = label_binarize(y, classes=[0, 1, 2])
    n_classes = y_bin.shape[1]
    y_score = cross_val_predict(best_rf, X, y, cv=cv, method='predict_proba')

    plt.figure(figsize=(8, 6))
    colors = ['#2b5c8f', '#d95f02', '#7570b3']
    for i in range(n_classes):
        fpr, tpr, _ = roc_curve(y_bin[:, i], y_score[:, i])
        roc_auc = auc(fpr, tpr)
        plt.plot(fpr, tpr, color=colors[i], lw=2.5,
                 label=f'{CLUSTER_LABELS[i]} (AUC = {roc_auc:.2f})')

    plt.plot([0, 1], [0, 1], 'k--', lw=1.5, alpha=0.7)
    plt.xlim([0.0, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel('False Positive Rate', fontsize=11)
    plt.ylabel('True Positive Rate', fontsize=11)
    plt.title('Multi-Class ROC Performance (Sequence-Only Predictor)', fontsize=13, fontweight='bold')
    plt.legend(loc="lower right", fontsize=10)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "04_roc_curves.png"), dpi=300)
    plt.close()

    print(f"\n🎉 Successfully created all ML figures and datasets in '{output_dir}'!")

if __name__ == "__main__":
    main()
