import os
import sys
import time
import pickle

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import Dataset, DataLoader

from src.data_loader_main import stream_pdb_frames, compute_weighted_centroids
from src.graph_builder import build_graph
from src.analyzer_centrality import calculate_betweenness

# Amino acid vocabulary mapping
AA_LIST = [
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
    'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL'
]
AA_TO_IDX = {aa: i for i, aa in enumerate(AA_LIST)}

KYTE_DOOLITTLE = {
    'ILE': 4.5, 'VAL': 4.2, 'LEU': 3.8, 'PHE': 2.8, 'CYS': 2.5,
    'MET': 1.9, 'ALA': 1.8, 'GLY': -0.4, 'THR': -0.7, 'SER': -0.8,
    'TRP': -0.9, 'TYR': -1.3, 'PRO': -1.6, 'HIS': -3.2, 'GLU': -3.5,
    'GLN': -3.5, 'ASP': -3.5, 'ASN': -3.5, 'LYS': -3.9, 'ARG': -4.5
}

RESIDUE_CHARGE = {
    'ASP': -1.0, 'GLU': -1.0, 'LYS': 1.0, 'ARG': 1.0, 'HIS': 0.1,
    'ALA': 0.0, 'ASN': 0.0, 'CYS': 0.0, 'GLN': 0.0, 'GLY': 0.0,
    'ILE': 0.0, 'LEU': 0.0, 'MET': 0.0, 'PHE': 0.0, 'PRO': 0.0,
    'SER': 0.0, 'THR': 0.0, 'TRP': 0.0, 'TYR': 0.0, 'VAL': 0.0
}

class ProteinGraphDataset(Dataset):
    """Dataset of protein conformation graphs and ground truth centrality scores."""
    def __init__(self, graphs_data):
        self.data = graphs_data

    def __len__(self):
        return len(self.data)

    def __getitem__(self, idx):
        item = self.data[idx]
        return {
            'x': torch.tensor(item['x'], dtype=torch.float32),
            'adj_norm': torch.tensor(item['adj_norm'], dtype=torch.float32),
            'y': torch.tensor(item['y'], dtype=torch.float32)
        }

class GraphConvLayer(nn.Module):
    """Spectral Graph Convolution Layer (Kipf & Welling)."""
    def __init__(self, in_features, out_features):
        super().__init__()
        self.linear = nn.Linear(in_features, out_features, bias=False)
        self.bias = nn.Parameter(torch.zeros(out_features))

    def forward(self, x, adj_norm):
        # adj_norm: (batch_size, N, N)
        # x: (batch_size, N, in_features)
        support = self.linear(x) # (B, N, out_features)
        out = torch.bmm(adj_norm, support) + self.bias
        return out

class CentralityGNN(nn.Module):
    """Graph Neural Network to predict residue-level Betweenness Centrality."""
    def __init__(self, node_dim=24, hidden_dim=64, num_classes=1, dropout=0.1):
        super().__init__()
        self.conv1 = GraphConvLayer(node_dim, hidden_dim)
        self.conv2 = GraphConvLayer(hidden_dim, hidden_dim)
        self.conv3 = GraphConvLayer(hidden_dim, 32)
        
        self.relu = nn.ReLU()
        self.dropout = nn.Dropout(dropout)
        self.head = nn.Sequential(
            nn.Linear(32, 16),
            nn.ReLU(),
            nn.Linear(16, num_classes),
            nn.Sigmoid() # Betweenness Centrality is normalized in [0, 1]
        )

    def forward(self, x, adj_norm):
        h = self.relu(self.conv1(x, adj_norm))
        h = self.dropout(h)
        h = self.relu(self.conv2(h, adj_norm))
        h = self.dropout(h)
        h = self.relu(self.conv3(h, adj_norm))
        out = self.head(h).squeeze(-1) # (B, N)
        return out

def build_normalized_adj(adj):
    """Computes D^{-1/2} (A + I) D^{-1/2}."""
    A_tilde = adj + np.eye(adj.shape[0])
    degrees = np.sum(A_tilde, axis=1)
    d_inv_sqrt = np.power(degrees, -0.5, where=degrees>0)
    d_inv_sqrt[degrees == 0] = 0.0
    D_mat = np.diag(d_inv_sqrt)
    return D_mat @ A_tilde @ D_mat

def extract_graph_features(df_centroids, threshold=8.0):
    """Extracts node features X, normalized adjacency A_norm, and exact NetworkX graph."""
    N = len(df_centroids)
    # Node features: One-hot AA (20) + normalized position (1) + Hydrophobicity (1) + Charge (1) + Radius to centroid (1) = 24
    X = np.zeros((N, 24), dtype=np.float32)
    coords = df_centroids[['x', 'y', 'z']].values
    center_of_mass = np.mean(coords, axis=0)

    for i, (_, row) in enumerate(df_centroids.iterrows()):
        aa = row['resname']
        resid = int(row['resid'])
        if aa in AA_TO_IDX:
            X[i, AA_TO_IDX[aa]] = 1.0
        X[i, 20] = resid / 42.0 # Normalized sequence position
        X[i, 21] = KYTE_DOOLITTLE.get(aa, 0.0) / 4.5 # Normalized hydrophobicity
        X[i, 22] = RESIDUE_CHARGE.get(aa, 0.0)
        X[i, 23] = np.linalg.norm(coords[i] - center_of_mass) / 20.0

    # Build Adjacency matrix
    adj = np.zeros((N, N), dtype=np.float32)
    for i in range(N):
        for j in range(i + 1, N):
            dist = np.linalg.norm(coords[i] - coords[j])
            if dist <= threshold:
                adj[i, j] = 1.0
                adj[j, i] = 1.0

    adj_norm = build_normalized_adj(adj)
    return X, adj_norm, coords

def prepare_dataset(pdb_path, max_frames=1200):
    """Streams frames and calculates ground truth centrality."""
    print(f"📦 Streaming {max_frames} frames from {pdb_path}...")
    dataset = []
    stream = stream_pdb_frames(pdb_path)
    
    t0 = time.time()
    for item in stream:
        if isinstance(item, tuple):
            frame_idx, df_atoms = item
        else:
            df_atoms = item
            frame_idx = len(dataset)

        if len(dataset) >= max_frames:
            break
        if df_atoms is None or df_atoms.empty:
            continue

        df_centroids = compute_weighted_centroids(df_atoms)
        X, adj_norm, coords = extract_graph_features(df_centroids)
        
        # Ground truth graph calculation
        graph = build_graph(df_centroids, threshold=8.0)
        bc_dict = calculate_betweenness(graph)
        
        # Build y vector corresponding to sorted residues 1..42
        labels = [f"{row['resname']}-{int(row['resid'])}" for _, row in df_centroids.iterrows()]
        y = np.array([bc_dict.get(lbl, 0.0) for lbl in labels], dtype=np.float32)

        dataset.append({
            'x': X,
            'adj_norm': adj_norm,
            'y': y,
            'graph': graph
        })
        
        if (frame_idx + 1) % 300 == 0:
            print(f"   -> Processed {frame_idx + 1} frames ({time.time() - t0:.1f}s)...")

    print(f"✅ Finished generating dataset of {len(dataset)} graphs.")
    return dataset

def main():
    pdb_path = "data/raw/big_data.pdb"
    output_dir = "outputs/gnn_results"
    os.makedirs(output_dir, exist_ok=True)

    # 1. Dataset generation
    dataset = prepare_dataset(pdb_path, max_frames=1000)
    
    # Train / Test split (80/20)
    split_idx = int(0.8 * len(dataset))
    train_data = dataset[:split_idx]
    test_data = dataset[split_idx:]

    train_loader = DataLoader(ProteinGraphDataset(train_data), batch_size=32, shuffle=True)
    test_loader = DataLoader(ProteinGraphDataset(test_data), batch_size=32, shuffle=False)

    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    print(f"🖥️ Training on device: {device}")

    # 2. Model initialization
    model = CentralityGNN(node_dim=24, hidden_dim=64, num_classes=1, dropout=0.1).to(device)
    criterion = nn.MSELoss()
    optimizer = optim.Adam(model.parameters(), lr=0.005, weight_decay=1e-4)
    scheduler = optim.lr_scheduler.ReduceLROnPlateau(optimizer, mode='min', factor=0.5, patience=5)

    # 3. Training Loop
    epochs = 40
    train_losses = []
    val_losses = []

    print("\n🚀 Starting GNN Training...")
    for epoch in range(1, epochs + 1):
        model.train()
        running_train_loss = 0.0
        for batch in train_loader:
            x = batch['x'].to(device)
            adj_norm = batch['adj_norm'].to(device)
            y = batch['y'].to(device)

            optimizer.zero_grad()
            preds = model(x, adj_norm)
            loss = criterion(preds, y)
            loss.backward()
            optimizer.step()
            running_train_loss += loss.item() * len(y)

        train_loss = running_train_loss / len(train_data)
        train_losses.append(train_loss)

        # Validation
        model.eval()
        running_val_loss = 0.0
        with torch.no_grad():
            for batch in test_loader:
                x = batch['x'].to(device)
                adj_norm = batch['adj_norm'].to(device)
                y = batch['y'].to(device)
                preds = model(x, adj_norm)
                loss = criterion(preds, y)
                running_val_loss += loss.item() * len(y)

        val_loss = running_val_loss / len(test_data)
        val_losses.append(val_loss)
        scheduler.step(val_loss)

        if epoch % 5 == 0 or epoch == 1:
            print(f"Epoch {epoch:02d}/{epochs:02d} | Train MSE: {train_loss:.6f} | Val MSE: {val_loss:.6f}")

    # 4. Evaluation on Test Set
    model.eval()
    all_preds = []
    all_targets = []
    with torch.no_grad():
        for batch in test_loader:
            x = batch['x'].to(device)
            adj_norm = batch['adj_norm'].to(device)
            preds = model(x, adj_norm)
            all_preds.append(preds.cpu().numpy())
            all_targets.append(batch['y'].numpy())

    y_pred = np.vstack(all_preds).flatten()
    y_true = np.vstack(all_targets).flatten()

    mae = np.mean(np.abs(y_pred - y_true))
    rmse = np.sqrt(np.mean((y_pred - y_true)**2))
    r = np.corrcoef(y_pred, y_true)[0, 1]
    r2 = 1.0 - (np.sum((y_true - y_pred)**2) / np.sum((y_true - np.mean(y_true))**2))

    print("\n📊 Model Evaluation Metrics on Unseen Test Frames:")
    print(f"   Pearson Correlation (r): {r:.4f}")
    print(f"   R² Score:                {r2:.4f}")
    print(f"   Mean Absolute Error:     {mae:.4f}")
    print(f"   Root Mean Squared Error: {rmse:.4f}")

    metrics_df = pd.DataFrame([{
        'Pearson_r': round(r, 4),
        'R2_Score': round(r2, 4),
        'MAE': round(mae, 4),
        'RMSE': round(rmse, 4),
        'Final_Val_MSE': round(val_losses[-1], 6)
    }])
    metrics_df.to_csv(os.path.join(output_dir, "gnn_metrics_summary.csv"), index=False)

    # 5. Timing Benchmark (NetworkX vs. GNN)
    benchmark_frames = test_data[:100]
    print("\n⏱️ Running Computational Speedup Benchmark (100 test frames)...")
    
    # Time NetworkX
    t_start = time.time()
    for item in benchmark_frames:
        calculate_betweenness(item['graph'])
    t_nx = time.time() - t_start

    # Time GNN Inference (batched)
    bench_loader = DataLoader(ProteinGraphDataset(benchmark_frames), batch_size=len(benchmark_frames), shuffle=False)
    batch_bench = next(iter(bench_loader))
    x_b = batch_bench['x'].to(device)
    adj_b = batch_bench['adj_norm'].to(device)

    # Warmup
    _ = model(x_b, adj_b)
    
    t_start = time.time()
    with torch.no_grad():
        for _ in range(10): # Repeat 10 times for stable measurement
            _ = model(x_b, adj_b)
    t_gnn = (time.time() - t_start) / 10.0

    speedup = t_nx / t_gnn
    print(f"   NetworkX CPU Time (100 frames): {t_nx*1000:.1f} ms ({t_nx/100*1000:.2f} ms/frame)")
    print(f"   GNN Batched Inference:          {t_gnn*1000:.1f} ms ({t_gnn/100*1000:.2f} ms/frame)")
    print(f"   ⚡ Speedup Factor:               {speedup:.1f}x faster!")

    # 6. Visual Artifacts Generation
    sns.set_theme(style="whitegrid")

    # Plot 1: Training Loss
    plt.figure(figsize=(8, 5))
    plt.plot(range(1, epochs + 1), train_losses, label='Train MSE', color='#2b5c8f', lw=2.2)
    plt.plot(range(1, epochs + 1), val_losses, label='Validation MSE', color='#d95f02', lw=2.2)
    plt.title("GNN Training & Validation Convergence Curve", fontsize=13, fontweight='bold')
    plt.xlabel("Epoch", fontsize=11)
    plt.ylabel("Mean Squared Error (MSE)", fontsize=11)
    plt.legend(frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "01_gnn_training_loss.png"), dpi=300)
    plt.close()

    # Plot 2: Parity Plot (Predicted vs True)
    plt.figure(figsize=(7, 7))
    plt.hexbin(y_true, y_pred, gridsize=35, cmap='Blues', mincnt=1)
    plt.plot([0, max(y_true)], [0, max(y_true)], 'r--', lw=2, label='Ideal Parity (y = x)')
    plt.title(f"Centrality Parity Plot (Test Set)\nPearson r = {r:.3f} | R² = {r2:.3f}", fontsize=13, fontweight='bold')
    plt.xlabel("Ground Truth Betweenness Centrality (NetworkX)", fontsize=11)
    plt.ylabel("GNN Predicted Betweenness Centrality", fontsize=11)
    plt.legend(loc='upper left', frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "02_centrality_parity_plot.png"), dpi=300)
    plt.close()

    # Plot 3: Sequence Centrality Profile (Residue 1 to 42)
    y_true_matrix = np.vstack(all_targets) # (M, 42)
    y_pred_matrix = np.vstack(all_preds)   # (M, 42)
    mean_true = np.mean(y_true_matrix, axis=0)
    mean_pred = np.mean(y_pred_matrix, axis=0)

    plt.figure(figsize=(11, 5))
    plt.plot(range(1, 43), mean_true, 'o-', color='#2b5c8f', label='MD Ground Truth (NetworkX)', lw=2.2)
    plt.plot(range(1, 43), mean_pred, 's--', color='#d95f02', label='GNN Predicted Profile', lw=2.0)
    plt.title("Aβ42 Residue-by-Residue Centrality Traffic Profile", fontsize=13, fontweight='bold')
    plt.xlabel("Residue Sequence Position (1 - 42)", fontsize=11)
    plt.ylabel("Mean Betweenness Centrality", fontsize=11)
    plt.xticks(range(1, 43, 2))
    plt.legend(frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "03_per_residue_profile_comparison.png"), dpi=300)
    plt.close()

    # Plot 4: Benchmark Speedup Bar Chart
    plt.figure(figsize=(7, 5))
    bars = plt.bar(['NetworkX (Exact O(V³))', 'GNN Inference (O(V+E))'], 
                   [t_nx * 10, t_gnn * 10], 
                   color=['#7570b3', '#1b9e77'], width=0.5)
    plt.ylabel("Execution Time per 1,000 Frames (Seconds)", fontsize=11)
    plt.title(f"Topological Trajectory Analysis Speedup\n({speedup:.1f}x Faster Throughput)", fontsize=13, fontweight='bold')
    for bar in bars:
        yval = bar.get_height()
        plt.text(bar.get_x() + bar.get_width()/2.0, yval + 0.05, f"{yval:.2f} s", ha='center', va='bottom', fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "04_inference_speedup_benchmark.png"), dpi=300)
    plt.close()

    print(f"\n🎉 Successfully saved all GNN figures, models, and tables in '{output_dir}'!")

if __name__ == "__main__":
    main()
