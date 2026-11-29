import os
import sys
import time
import pickle
import numpy as np
import torch
from torch_geometric.data import Data

# Ensure project root is in sys.path
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '../../')))

from src.data_loader_main import stream_pdb_frames, compute_weighted_centroids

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

def extract_node_features(df_centroids, seq_len=42):
    """
    Extracts strictly allowed node features (23 dimensions):
    - One-hot AA type (20)
    - Normalized hydrophobicity (1)
    - Net charge (1)
    - Relative position (1)
    NO degree-derived or clique/centrality features included!
    """
    N = len(df_centroids)
    X = np.zeros((N, 23), dtype=np.float32)
    for i, (_, row) in enumerate(df_centroids.iterrows()):
        aa = row['resname']
        resid = int(row['resid'])
        if aa in AA_TO_IDX:
            X[i, AA_TO_IDX[aa]] = 1.0
        X[i, 20] = KYTE_DOOLITTLE.get(aa, 0.0) / 4.5
        X[i, 21] = RESIDUE_CHARGE.get(aa, 0.0)
        X[i, 22] = (resid - 1.0) / (seq_len - 1.0)
    return torch.tensor(X, dtype=torch.float32)

def extract_edge_data(coords, threshold=8.0):
    """
    Builds 8.0 Å contact graph with edge attributes:
    - distance (Å)
    - 3D angle (degrees, as computed in graph_builder.py)
    """
    N = len(coords)
    edge_src, edge_dst = [], []
    edge_attrs = []

    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            pos1 = coords[i]
            pos2 = coords[j]
            dist = float(np.linalg.norm(pos1 - pos2))
            if dist <= threshold:
                dot = np.dot(pos1, pos2)
                norm1 = np.linalg.norm(pos1)
                norm2 = np.linalg.norm(pos2)
                if norm1 == 0 or norm2 == 0:
                    angle_deg = 0.0
                else:
                    cos_theta = np.clip(dot / (norm1 * norm2), -1.0, 1.0)
                    angle_deg = float(np.degrees(np.arccos(cos_theta)))

                edge_src.append(i)
                edge_dst.append(j)
                edge_attrs.append([dist / threshold, angle_deg / 180.0]) # Normalized

    if len(edge_src) == 0:
        edge_index = torch.empty((2, 0), dtype=torch.long)
        edge_attr = torch.empty((0, 2), dtype=torch.float32)
    else:
        edge_index = torch.tensor([edge_src, edge_dst], dtype=torch.long)
        edge_attr = torch.tensor(edge_attrs, dtype=torch.float32)

    return edge_index, edge_attr

def main():
    pdb_path = "data/processed/newData.pdb"
    checkpoint_path = "outputs/checkpoints/checkpoint_100010.pkl"
    output_dir = "outputs/gnn_dataset"
    os.makedirs(output_dir, exist_ok=True)
    output_file = os.path.join(output_dir, "pyg_dataset_5000.pt")

    print(f"📖 Loading ground truth checkpoint from {checkpoint_path}...")
    t0 = time.time()
    with open(checkpoint_path, 'rb') as f:
        checkpoint = pickle.load(f)
    print(f"   Checkpoint loaded in {time.time() - t0:.2f}s.")

    history_topology = checkpoint['history_topology']
    history_centrality = checkpoint['history_centrality']
    total_ckpt_frames = len(history_topology)
    print(f"   Total frames in checkpoint: {total_ckpt_frames}")

    step = 20
    target_sample_count = 5000
    print(f"\n🔬 Subsampling every {step}th frame across 100,000 frames to produce {target_sample_count} PyG graphs...")

    data_list = []
    stream = stream_pdb_frames(pdb_path)

    t_start = time.time()
    sampled_count = 0

    for item in stream:
        if isinstance(item, tuple):
            frame_idx, df_atoms = item
        else:
            frame_idx = sampled_count * step
            df_atoms = item

        if frame_idx % step != 0:
            continue
        if frame_idx >= total_ckpt_frames:
            break
        if df_atoms is None or df_atoms.empty:
            continue

        df_centroids = compute_weighted_centroids(df_atoms)
        coords = df_centroids[['x', 'y', 'z']].values
        labels = [f"{row['resname']}-{int(row['resid'])}" for _, row in df_centroids.iterrows()]

        # Node features (23 dims)
        x = extract_node_features(df_centroids)

        # Edge index and edge attributes (distance & angle)
        edge_index, edge_attr = extract_edge_data(coords, threshold=8.0)

        # Ground truth targets for this frame
        frame_topo = history_topology[frame_idx]
        frame_bc = history_centrality[frame_idx]

        clique_nodes = {n for s in frame_topo.get('4-clique', []) for n in s}
        motif_nodes = clique_nodes.union({n for s in frame_topo.get('kite', []) for n in s})

        y_clique = torch.tensor([1.0 if lbl in clique_nodes else 0.0 for lbl in labels], dtype=torch.float32)
        y_motif = torch.tensor([1.0 if lbl in motif_nodes else 0.0 for lbl in labels], dtype=torch.float32)
        y_centrality = torch.tensor([frame_bc.get(lbl, 0.0) for lbl in labels], dtype=torch.float32)

        data = Data(
            x=x,
            edge_index=edge_index,
            edge_attr=edge_attr,
            y_clique=y_clique,
            y_motif=y_motif,
            y_centrality=y_centrality,
            frame_idx=frame_idx,
            num_nodes=len(labels)
        )
        data_list.append(data)
        sampled_count += 1

        if sampled_count % 500 == 0:
            elapsed = time.time() - t_start
            print(f"   -> Sampled {sampled_count}/{target_sample_count} frames (jumped up to frame {frame_idx}) [{elapsed:.1f}s]...")

        if sampled_count >= target_sample_count:
            break

    print(f"\n💾 Saving {len(data_list)} PyG Data graphs to {output_file}...")
    torch.save(data_list, output_file)
    print(f"✅ Successfully exported PyG dataset in {time.time() - t_start:.2f}s!")

if __name__ == "__main__":
    main()
