import os
import sys
import time
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.loader import DataLoader
from torch_geometric.nn import GCNConv, GATConv

from sklearn.metrics import roc_auc_score, average_precision_score, r2_score
from scipy.stats import spearmanr, pearsonr

# -------------------------------------------------------------
# 1. GNN Model Architectures
# -------------------------------------------------------------
class GCNModel(nn.Module):
    """3-layer Graph Convolutional Network."""
    def __init__(self, in_channels=23, hidden_dim=64, num_classes=1, is_regression=False, dropout=0.1):
        super().__init__()
        self.is_regression = is_regression
        self.conv1 = GCNConv(in_channels, hidden_dim)
        self.bn1 = nn.BatchNorm1d(hidden_dim)
        self.conv2 = GCNConv(hidden_dim, hidden_dim)
        self.bn2 = nn.BatchNorm1d(hidden_dim)
        self.conv3 = GCNConv(hidden_dim, 32)
        self.bn3 = nn.BatchNorm1d(32)
        self.dropout = nn.Dropout(dropout)

        self.head = nn.Sequential(
            nn.Linear(32, 16),
            nn.ReLU(),
            nn.Linear(16, num_classes)
        )

    def forward(self, x, edge_index, edge_attr=None):
        h = F.relu(self.bn1(self.conv1(x, edge_index)))
        h = self.dropout(h)
        h = F.relu(self.bn2(self.conv2(h, edge_index)))
        h = self.dropout(h)
        h = F.relu(self.bn3(self.conv3(h, edge_index)))
        out = self.head(h).squeeze(-1)
        if self.is_regression:
            out = F.relu(out) # Centrality is non-negative
        return out

class GATModel(nn.Module):
    """Graph Attention Network with distance & angle edge features."""
    def __init__(self, in_channels=23, hidden_dim=32, heads=2, edge_dim=2, num_classes=1, is_regression=False, dropout=0.1):
        super().__init__()
        self.is_regression = is_regression
        self.conv1 = GATConv(in_channels, hidden_dim, heads=heads, edge_dim=edge_dim)
        self.bn1 = nn.BatchNorm1d(hidden_dim * heads)
        self.conv2 = GATConv(hidden_dim * heads, hidden_dim, heads=heads, edge_dim=edge_dim)
        self.bn2 = nn.BatchNorm1d(hidden_dim * heads)
        self.dropout = nn.Dropout(dropout)

        in_head = hidden_dim * heads
        self.head = nn.Sequential(
            nn.Linear(in_head, 16),
            nn.ReLU(),
            nn.Linear(16, num_classes)
        )

    def forward(self, x, edge_index, edge_attr=None):
        h = F.relu(self.bn1(self.conv1(x, edge_index, edge_attr=edge_attr)))
        h = self.dropout(h)
        h = F.relu(self.bn2(self.conv2(h, edge_index, edge_attr=edge_attr)))
        out = self.head(h).squeeze(-1)
        if self.is_regression:
            out = F.relu(out) # Centrality is non-negative
        return out

# -------------------------------------------------------------
# 2. Training and Evaluation Routine
# -------------------------------------------------------------
def train_and_eval(model, train_loader, test_loader, target_key, is_regression=False, epochs=35, lr=0.003, device='cpu'):
    model.to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=1e-4)
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer, mode='min', factor=0.5, patience=4)
    loss_fn = nn.MSELoss() if is_regression else nn.BCEWithLogitsLoss()

    for epoch in range(1, epochs + 1):
        model.train()
        total_loss = 0.0
        for batch in train_loader:
            batch = batch.to(device)
            optimizer.zero_grad()
            preds = model(batch.x, batch.edge_index, batch.edge_attr)
            target = getattr(batch, target_key)
            loss = loss_fn(preds, target)
            loss.backward()
            optimizer.step()
            total_loss += loss.item() * batch.num_graphs

        avg_loss = total_loss / len(train_loader.dataset)
        scheduler.step(avg_loss)

    # Evaluation
    model.eval()
    all_preds = []
    all_targets = []
    with torch.no_grad():
        for batch in test_loader:
            batch = batch.to(device)
            preds = model(batch.x, batch.edge_index, batch.edge_attr)
            target = getattr(batch, target_key)
            if not is_regression:
                preds = torch.sigmoid(preds)
            all_preds.append(preds.cpu().numpy())
            all_targets.append(target.cpu().numpy())

    y_pred = np.concatenate(all_preds)
    y_true = np.concatenate(all_targets)
    return y_pred, y_true

def main():
    dataset_path = "outputs/gnn_dataset/pyg_dataset_5000.pt"
    output_dir = "outputs/gnn_comparison"
    os.makedirs(output_dir, exist_ok=True)

    print(f"📦 Loading dataset from {dataset_path}...")
    dataset = torch.load(dataset_path, weights_only=False)
    total_graphs = len(dataset)
    print(f"   Loaded {total_graphs} graphs.")

    # Chronological Time Split: 60% Train (1200 graphs) / 40% Test (800 graphs)
    split_idx = int(0.6 * total_graphs)
    train_data = dataset[:split_idx]
    test_data = dataset[split_idx:]
    print(f"⏱️ Train: {len(train_data)} frames | Test: {len(test_data)} frames")

    train_loader = DataLoader(train_data, batch_size=32, shuffle=True)
    test_loader = DataLoader(test_data, batch_size=32, shuffle=False)
    device = 'cuda' if torch.cuda.is_available() else 'cpu'

    # ==========================================
    # Task 1: Binary 4-Clique Hub Prediction
    # ==========================================
    print("\n" + "="*50)
    print("🎯 Task 1: Binary 4-Clique Prediction (AUROC / AP)")
    print("="*50)

    # GCN Binary
    print("Training GCN on Binary 4-Clique task...")
    gcn_bin = GCNModel(in_channels=23, hidden_dim=64, num_classes=1, is_regression=False)
    p_gcn_bin, y_test_bin = train_and_eval(gcn_bin, train_loader, test_loader, 'y_clique', is_regression=False, epochs=35, device=device)
    auc_gcn = roc_auc_score(y_test_bin, p_gcn_bin)
    ap_gcn = average_precision_score(y_test_bin, p_gcn_bin)

    # GAT Binary
    print("Training GAT on Binary 4-Clique task...")
    gat_bin = GATModel(in_channels=23, hidden_dim=32, heads=2, edge_dim=2, num_classes=1, is_regression=False)
    p_gat_bin, _ = train_and_eval(gat_bin, train_loader, test_loader, 'y_clique', is_regression=False, epochs=35, device=device)
    auc_gat = roc_auc_score(y_test_bin, p_gat_bin)
    ap_gat = average_precision_score(y_test_bin, p_gat_bin)

    print(f"   GCN Binary: AUROC = {auc_gcn:.4f} | AP = {ap_gcn:.4f}")
    print(f"   GAT Binary: AUROC = {auc_gat:.4f} | AP = {ap_gat:.4f}")

    # ==========================================
    # Task 2: Continuous Centrality Regression
    # ==========================================
    print("\n" + "="*50)
    print("🎯 Task 2: Betweenness Centrality Regression (R² / Spearman)")
    print("="*50)

    # GCN Centrality
    print("Training GCN on Centrality task...")
    gcn_cent = GCNModel(in_channels=23, hidden_dim=64, num_classes=1, is_regression=True)
    p_gcn_cent, y_test_cent = train_and_eval(gcn_cent, train_loader, test_loader, 'y_centrality', is_regression=True, epochs=40, lr=0.005, device=device)
    r2_gcn = r2_score(y_test_cent, p_gcn_cent)
    sp_gcn, _ = spearmanr(y_test_cent, p_gcn_cent)
    pe_gcn, _ = pearsonr(y_test_cent, p_gcn_cent)
    mae_gcn = np.mean(np.abs(p_gcn_cent - y_test_cent))

    # GAT Centrality
    print("Training GAT on Centrality task...")
    gat_cent = GATModel(in_channels=23, hidden_dim=32, heads=2, edge_dim=2, num_classes=1, is_regression=True)
    p_gat_cent, _ = train_and_eval(gat_cent, train_loader, test_loader, 'y_centrality', is_regression=True, epochs=40, lr=0.005, device=device)
    r2_gat = r2_score(y_test_cent, p_gat_cent)
    sp_gat, _ = spearmanr(y_test_cent, p_gat_cent)
    pe_gat, _ = pearsonr(y_test_cent, p_gat_cent)
    mae_gat = np.mean(np.abs(p_gat_cent - y_test_cent))

    print(f"   GCN Centrality: R² = {r2_gcn:.4f} | Spearman ρ = {sp_gcn:.4f} | Pearson r = {pe_gcn:.4f} | MAE = {mae_gcn:.4f}")
    print(f"   GAT Centrality: R² = {r2_gat:.4f} | Spearman ρ = {sp_gat:.4f} | Pearson r = {pe_gat:.4f} | MAE = {mae_gat:.4f}")

    # ==========================================
    # Master Comparison Table (Baselines vs GNNs)
    # ==========================================
    # Load baseline metrics
    baseline_csv = "outputs/baseline_results/baseline_metrics.csv"
    if os.path.exists(baseline_csv):
        base_df = pd.read_csv(baseline_csv)
    else:
        base_df = pd.DataFrame()

    gnn_results = [
        {
            'Model': 'GCN (Graph Convolutional Network)',
            'Binary_AUROC': round(auc_gcn, 4),
            'Binary_AP': round(ap_gcn, 4),
            'Centrality_R2': round(r2_gcn, 4),
            'Centrality_Spearman': round(sp_gcn, 4),
            'Centrality_Pearson': round(pe_gcn, 4),
            'Centrality_MAE': round(mae_gcn, 4)
        },
        {
            'Model': 'GAT (Graph Attention + Edge Attributes)',
            'Binary_AUROC': round(auc_gat, 4),
            'Binary_AP': round(ap_gat, 4),
            'Centrality_R2': round(r2_gat, 4),
            'Centrality_Spearman': round(sp_gat, 4),
            'Centrality_Pearson': round(pe_gat, 4),
            'Centrality_MAE': round(mae_gat, 4)
        }
    ]
    gnn_df = pd.DataFrame(gnn_results)

    # Combine
    if not base_df.empty:
        for col in ['Centrality_Pearson', 'Centrality_MAE']:
            if col not in base_df.columns:
                base_df[col] = np.nan
        full_comparison = pd.concat([base_df, gnn_df], ignore_index=True)
    else:
        full_comparison = gnn_df

    comp_path = os.path.join(output_dir, "full_model_benchmark_comparison.csv")
    full_comparison.to_csv(comp_path, index=False)
    print("\n" + "="*50)
    print("🏆 Full Model Benchmark Comparison (Test Set):")
    print("="*50)
    print(full_comparison.to_string(index=False))

    # Save test predictions for aggregation & Super-Spot rediscovery
    pred_save_path = os.path.join(output_dir, "test_predictions.pt")
    torch.save({
        'gat_prob_bin': p_gat_bin,
        'gat_pred_cent': p_gat_cent,
        'gcn_prob_bin': p_gcn_bin,
        'gcn_pred_cent': p_gcn_cent,
        'y_true_bin': y_test_bin,
        'y_true_cent': y_test_cent,
        'num_test_frames': len(test_data),
        'test_frames_list': test_data
    }, pred_save_path)
    print(f"\n💾 Saved test predictions for aggregation to: {pred_save_path}")

if __name__ == "__main__":
    main()
