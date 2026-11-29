import os
import sys
import numpy as np
import pandas as pd
import torch
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.ensemble import GradientBoostingClassifier, GradientBoostingRegressor
from sklearn.metrics import roc_auc_score, average_precision_score, r2_score
from scipy.stats import spearmanr

def main():
    dataset_path = "outputs/gnn_dataset/pyg_dataset_5000.pt"
    output_dir = "outputs/baseline_results"
    os.makedirs(output_dir, exist_ok=True)

    print(f"📦 Loading dataset from {dataset_path}...")
    dataset = torch.load(dataset_path, weights_only=False)
    total_graphs = len(dataset)
    print(f"   Loaded {total_graphs} graphs.")

    # Chronological Time Split: 60% Train (first 1200) / 40% Test (last 800)
    split_idx = int(0.6 * total_graphs)
    train_graphs = dataset[:split_idx]
    test_graphs = dataset[split_idx:]
    print(f"⏱️ Chronological Time Split:")
    print(f"   Train set: {len(train_graphs)} frames (Frames {train_graphs[0].frame_idx} to {train_graphs[-1].frame_idx})")
    print(f"   Test set:  {len(test_graphs)} frames (Frames {test_graphs[0].frame_idx} to {test_graphs[-1].frame_idx})")

    # ==========================================
    # BASELINE 1: Sequence & Position Baseline
    # ==========================================
    # Features: Residue one-hot + position (from node features x)
    print("\n----------------------------------------------------")
    print("🔬 Running Baseline 1: Sequence & Position Only...")
    print("----------------------------------------------------")

    X_train_seq = []
    y_train_clique = []
    y_train_centrality = []
    for g in train_graphs:
        X_train_seq.append(g.x.numpy())
        y_train_clique.append(g.y_clique.numpy())
        y_train_centrality.append(g.y_centrality.numpy())

    X_train_seq = np.vstack(X_train_seq)
    y_train_clique = np.concatenate(y_train_clique)
    y_train_centrality = np.concatenate(y_train_centrality)

    X_test_seq = []
    y_test_clique = []
    y_test_centrality = []
    for g in test_graphs:
        X_test_seq.append(g.x.numpy())
        y_test_clique.append(g.y_clique.numpy())
        y_test_centrality.append(g.y_centrality.numpy())

    X_test_seq = np.vstack(X_test_seq)
    y_test_clique = np.concatenate(y_test_clique)
    y_test_centrality = np.concatenate(y_test_centrality)

    # 1A. Logistic Regression (Sequence)
    clf_seq = LogisticRegression(max_iter=1000, random_state=42)
    clf_seq.fit(X_train_seq, y_train_clique)
    p_test_seq_clique = clf_seq.predict_proba(X_test_seq)[:, 1]

    seq_auc = roc_auc_score(y_test_clique, p_test_seq_clique)
    seq_ap = average_precision_score(y_test_clique, p_test_seq_clique)

    # 1B. Ridge Regressor (Sequence)
    reg_seq = Ridge(alpha=1.0)
    reg_seq.fit(X_train_seq, y_train_centrality)
    pred_test_seq_cent = reg_seq.predict(X_test_seq)

    seq_r2 = r2_score(y_test_centrality, pred_test_seq_cent)
    seq_spearman, _ = spearmanr(y_test_centrality, pred_test_seq_cent)

    print(f"   [Sequence Baseline - Logistic/Ridge]:")
    print(f"     Binary Clique AUROC:       {seq_auc:.4f}")
    print(f"     Binary Clique AP:          {seq_ap:.4f}")
    print(f"     Centrality R²:             {seq_r2:.4f}")
    print(f"     Centrality Spearman ρ:     {seq_spearman:.4f}")

    # ==========================================
    # BASELINE 2: Mean Distance Matrix Baseline
    # ==========================================
    # Compute mean distance matrix across training frames
    print("\n----------------------------------------------------")
    print("🔬 Running Baseline 2: Mean Conformation Distance...")
    print("----------------------------------------------------")
    
    # In each frame, reconstruct the distance matrix from edge_index & edge_attr
    # Or average contact matrix across training frames
    num_nodes = 42
    train_contact_matrix = np.zeros((num_nodes, num_nodes), dtype=np.float32)
    for g in train_graphs:
        edge_index = g.edge_index.numpy()
        for k in range(edge_index.shape[1]):
            src, dst = edge_index[0, k], edge_index[1, k]
            train_contact_matrix[src, dst] += 1.0
    mean_contact_freq = train_contact_matrix / len(train_graphs)
    
    # Feature for each node i: its row in mean_contact_freq + mean contact degree
    mean_dist_features = np.zeros((num_nodes, num_nodes + 1), dtype=np.float32)
    for i in range(num_nodes):
        mean_dist_features[i, :num_nodes] = mean_contact_freq[i, :]
        mean_dist_features[i, num_nodes] = np.sum(mean_contact_freq[i, :])

    # Replicate for all train frames
    X_train_dist = np.tile(mean_dist_features, (len(train_graphs), 1))
    X_test_dist = np.tile(mean_dist_features, (len(test_graphs), 1))

    # 2A. Classifier on Mean Distance Profile
    clf_dist = LogisticRegression(max_iter=1000, random_state=42)
    clf_dist.fit(X_train_dist, y_train_clique)
    p_test_dist_clique = clf_dist.predict_proba(X_test_dist)[:, 1]

    dist_auc = roc_auc_score(y_test_clique, p_test_dist_clique)
    dist_ap = average_precision_score(y_test_clique, p_test_dist_clique)

    # 2B. Regressor on Mean Distance Profile
    reg_dist = Ridge(alpha=1.0)
    reg_dist.fit(X_train_dist, y_train_centrality)
    pred_test_dist_cent = reg_dist.predict(X_test_dist)

    dist_r2 = r2_score(y_test_centrality, pred_test_dist_cent)
    dist_spearman, _ = spearmanr(y_test_centrality, pred_test_dist_cent)

    print(f"   [Mean Distance Baseline - Logistic/Ridge]:")
    print(f"     Binary Clique AUROC:       {dist_auc:.4f}")
    print(f"     Binary Clique AP:          {dist_ap:.4f}")
    print(f"     Centrality R²:             {dist_r2:.4f}")
    print(f"     Centrality Spearman ρ:     {dist_spearman:.4f}")

    # ==========================================
    # Summary Table
    # ==========================================
    results = [
        {
            'Model': 'Baseline 1: Sequence & Position (Logistic/Ridge)',
            'Binary_AUROC': round(seq_auc, 4),
            'Binary_AP': round(seq_ap, 4),
            'Centrality_R2': round(seq_r2, 4),
            'Centrality_Spearman': round(seq_spearman, 4)
        },
        {
            'Model': 'Baseline 2: Mean Conformation Matrix (Logistic/Ridge)',
            'Binary_AUROC': round(dist_auc, 4),
            'Binary_AP': round(dist_ap, 4),
            'Centrality_R2': round(dist_r2, 4),
            'Centrality_Spearman': round(dist_spearman, 4)
        }
    ]

    summary_df = pd.DataFrame(results)
    out_csv = os.path.join(output_dir, "baseline_metrics.csv")
    summary_df.to_csv(out_csv, index=False)
    print("\n📊 Baseline Summary:")
    print(summary_df.to_string(index=False))
    print(f"\n💾 Saved baseline results to {out_csv}")

if __name__ == "__main__":
    main()
