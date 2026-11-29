import os
import sys
import pickle
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.metrics import roc_curve, precision_recall_curve, auc

def main():
    preds_path = "outputs/gnn_comparison/test_predictions.pt"
    comparison_csv = "outputs/gnn_comparison/full_model_benchmark_comparison.csv"
    superspots_csv = "outputs/clustering_results/clustered_spots.csv"
    output_dir = "outputs/rediscovery_results"
    os.makedirs(output_dir, exist_ok=True)

    print(f"📦 Loading predictions from {preds_path}...")
    data = torch_data = None
    import torch
    data = torch.load(preds_path, weights_only=False)

    num_test_frames = data['num_test_frames']
    num_nodes = 42

    # Shape: (800, 42)
    gat_prob_bin = data['gat_prob_bin'].reshape(num_test_frames, num_nodes)
    gcn_prob_bin = data['gcn_prob_bin'].reshape(num_test_frames, num_nodes)
    gat_pred_cent = data['gat_pred_cent'].reshape(num_test_frames, num_nodes)
    y_true_bin = data['y_true_bin'].reshape(num_test_frames, num_nodes)
    y_true_cent = data['y_true_cent'].reshape(num_test_frames, num_nodes)

    # 1. Aggregate over the 800 test frames
    mean_pred_clique = np.mean(gat_prob_bin, axis=0) # (42,)
    mean_true_clique = np.mean(y_true_bin, axis=0)   # (42,)
    mean_pred_cent = np.mean(gat_pred_cent, axis=0)  # (42,)
    mean_true_cent = np.mean(y_true_cent, axis=0)    # (42,)

    # 2. Map Super-Spot presence from clustered_spots.csv
    print(f"📖 Loading 51 ground-truth Super-Spots from {superspots_csv}...")
    ss_df = pd.read_csv(superspots_csv)
    
    # Track which residues appear in Cluster 0 (Core Anchors), Cluster 1 (Highways), Cluster 2 (Periphery)
    cluster_membership = {i: [] for i in range(1, 43)}
    superspot_participation_count = {i: 0 for i in range(1, 43)}

    import re
    for _, row in ss_df.iterrows():
        tokens = [t.strip() for t in row['Residues'].split('|')]
        cluster = int(row['Cluster'])
        for tok in tokens:
            m = re.match(r'[A-Z]{3}-(\d+)', tok)
            if m:
                resid = int(m.group(1))
                cluster_membership[resid].append(cluster)
                superspot_participation_count[resid] += 1

    # Build residue-level summary dataframe
    res_summary = []
    # Standard Aβ42 amino acid sequence
    ABETA_SEQ = [
        "ASP-1", "ALA-2", "GLU-3", "PHE-4", "ARG-5", "HIS-6", "ASP-7", "SER-8", "GLY-9", "TYR-10",
        "GLU-11", "VAL-12", "HIS-13", "HIS-14", "GLN-15", "LYS-16", "LEU-17", "VAL-18", "PHE-19", "PHE-20",
        "ALA-21", "GLU-22", "ASP-23", "VAL-24", "GLY-25", "SER-26", "ASN-27", "LYS-28", "GLY-29", "ALA-30",
        "ILE-31", "ILE-32", "GLY-33", "LEU-34", "MET-35", "VAL-36", "GLY-37", "GLY-38", "VAL-39", "VAL-40",
        "ILE-41", "ALA-42"
    ]

    for idx in range(num_nodes):
        resid = idx + 1
        clusters = cluster_membership[resid]
        dominant_cluster = max(set(clusters), key=clusters.count) if clusters else -1
        res_summary.append({
            'Residue_ID': resid,
            'Label': ABETA_SEQ[idx],
            'SuperSpot_Count': superspot_participation_count[resid],
            'Dominant_Cluster': dominant_cluster,
            'Mean_Pred_Clique_Prob': round(float(mean_pred_clique[idx]), 4),
            'Mean_True_Clique_Freq': round(float(mean_true_clique[idx]), 4),
            'Mean_Pred_Centrality': round(float(mean_pred_cent[idx]), 4),
            'Mean_True_Centrality': round(float(mean_true_cent[idx]), 4)
        })

    rediscovery_df = pd.DataFrame(res_summary)
    rediscovery_csv = os.path.join(output_dir, "rediscovered_residue_profiles.csv")
    rediscovery_df.to_csv(rediscovery_csv, index=False)
    print(f"💾 Saved residue profiles to {rediscovery_csv}")

    # ==========================================
    # VISUAL ARTIFACTS
    # ==========================================
    sns.set_theme(style="whitegrid")

    # Figure 1: Residue Profile Rediscovery
    plt.figure(figsize=(13, 6))
    x_axis = range(1, 43)
    plt.plot(x_axis, mean_true_clique, 'o-', color='#2b5c8f', label='Ground Truth 4-Clique Frequency (Pipeline)', lw=2.5, ms=6)
    plt.plot(x_axis, mean_pred_clique, 's--', color='#d95f02', label='GAT Predicted Hub Probability (Aggregated)', lw=2.2, ms=5)

    # Highlight Core Anchors (37-40) and Highway (23-29)
    plt.axvspan(36.5, 40.5, color='#a6cee3', alpha=0.35, label='Cluster 0: Core Anchors (Gly37–Val40)')
    plt.axvspan(22.5, 29.5, color='#fdbf6f', alpha=0.35, label='Cluster 1: Structural Highways (Asp23–Gly29)')

    plt.title(f"Aβ42 Hub Rediscovery: Aggregated GNN Predictions vs. Ground Truth Super-Spots\n(Evaluated over {num_test_frames} Unseen Future Test Frames)", fontsize=13, fontweight='bold')
    plt.xlabel("Residue Sequence Position (1 - 42)", fontsize=11)
    plt.ylabel("Hub Participation Probability / Frequency", fontsize=11)
    plt.xticks(range(1, 43, 2))
    plt.legend(loc='lower left', frameon=True, fontsize=10)
    plt.tight_layout()
    fig1_path = os.path.join(output_dir, "01_rediscovered_hubs_profile.png")
    plt.savefig(fig1_path, dpi=300)
    plt.close()
    print(f"   -> Created {fig1_path}")

    # Figure 2: Model Comparison Bar Chart
    if os.path.exists(comparison_csv):
        comp_df = pd.read_csv(comparison_csv)
        plt.figure(figsize=(10, 6))
        bar_data = comp_df.melt(id_vars='Model', value_vars=['Binary_AUROC', 'Binary_AP'], var_name='Metric', value_name='Score')
        ax = sns.barplot(x='Model', y='Score', hue='Metric', data=bar_data, palette=['#1f78b4', '#33a02c'])
        plt.title("Model Benchmark Comparison on Test Set (Time Split)\nBinary 4-Clique Hub Prediction", fontsize=13, fontweight='bold')
        plt.ylim(0.5, 1.0)
        plt.ylabel("Score", fontsize=11)
        plt.xticks(rotation=20, ha='right', fontsize=9)
        plt.legend(title="Evaluation Metric", loc='lower right')
        plt.tight_layout()
        fig2_path = os.path.join(output_dir, "02_model_comparison_benchmark.png")
        plt.savefig(fig2_path, dpi=300)
        plt.close()
        print(f"   -> Created {fig2_path}")

    # Figure 3: ROC & PR Curves
    plt.figure(figsize=(12, 5))
    
    # Subplot 1: ROC
    plt.subplot(1, 2, 1)
    fpr_gat, tpr_gat, _ = roc_curve(y_true_bin.flatten(), data['gat_prob_bin'].flatten())
    fpr_gcn, tpr_gcn, _ = roc_curve(y_true_bin.flatten(), data['gcn_prob_bin'].flatten())
    plt.plot(fpr_gat, tpr_gat, color='#d95f02', lw=2.2, label=f'GAT (AUROC = {auc(fpr_gat, tpr_gat):.3f})')
    plt.plot(fpr_gcn, tpr_gcn, color='#7570b3', lw=2.0, label=f'GCN (AUROC = {auc(fpr_gcn, tpr_gcn):.3f})')
    plt.plot([0, 1], [0, 1], 'k--', lw=1.2, alpha=0.7)
    plt.title("ROC Curves (Binary Clique Detection)", fontsize=12, fontweight='bold')
    plt.xlabel("False Positive Rate", fontsize=10)
    plt.ylabel("True Positive Rate", fontsize=10)
    plt.legend(loc="lower right")

    # Subplot 2: Precision-Recall
    plt.subplot(1, 2, 2)
    prec_gat, rec_gat, _ = precision_recall_curve(y_true_bin.flatten(), data['gat_prob_bin'].flatten())
    prec_gcn, rec_gcn, _ = precision_recall_curve(y_true_bin.flatten(), data['gcn_prob_bin'].flatten())
    plt.plot(rec_gat, prec_gat, color='#d95f02', lw=2.2, label=f'GAT (AP = {auc(rec_gat, prec_gat):.3f})')
    plt.plot(rec_gcn, prec_gcn, color='#7570b3', lw=2.0, label=f'GCN (AP = {auc(rec_gcn, prec_gcn):.3f})')
    plt.title("Precision-Recall Curves", fontsize=12, fontweight='bold')
    plt.xlabel("Recall", fontsize=10)
    plt.ylabel("Precision", fontsize=10)
    plt.legend(loc="lower left")

    plt.tight_layout()
    fig3_path = os.path.join(output_dir, "03_roc_pr_curves_comparison.png")
    plt.savefig(fig3_path, dpi=300)
    plt.close()
    print(f"   -> Created {fig3_path}")

    print("\n🎉 Rediscovery analysis complete! All figures saved in 'outputs/rediscovery_results/'.")

if __name__ == "__main__":
    main()
