import sys
import os

import pandas as pd
import numpy as np
import networkx as nx
import plotly.graph_objects as go

sys.path.insert(0, os.path.dirname(__file__))
from src.data_loader_main import stream_pdb_frames, compute_weighted_centroids
from src.graph_builder import build_graph

CSV_PATH  = "outputs/output.csv"
PDB_PATH  = "data/raw/big_data.pdb"
THRESHOLD = 8.0

HIGHLIGHT_COLORS = [
    "#FF0000",
    "#00FF00",
    "#0000FF",
    "#FFFF00",
    "#FF00FF"
]

# Reads the top 5 candidates from the CSV report.
def load_top5(csv_path: str) -> pd.DataFrame:
    df = pd.read_csv(csv_path).dropna(subset=["Residues"])
    return df.head(5).reset_index(drop=True)

# Converts a string of residues into a Python set.
def parse_residue_set(s: str) -> frozenset:
    return frozenset(r.strip() for r in s.split("|"))

# Reads just the first frame of the simulation to get atom coordinates.
def load_first_frame(pdb_path: str):
    frame_idx, df_atoms = next(stream_pdb_frames(pdb_path))
    print(f"  Frame {frame_idx}: {len(df_atoms)} atoms | "
          f"{df_atoms['resid'].nunique()} residues")
    return df_atoms

# Constructs the entire undirected network for the whole protein.
def build_full_graph(df_atoms) -> nx.Graph:
    g = build_graph(compute_weighted_centroids(df_atoms), threshold=THRESHOLD)
    print(f"  Graph: {g.number_of_nodes()} nodes, {g.number_of_edges()} edges")
    return g

# Finds specific structural hubs inside the larger network.
def find_subgraph_nodes(graph: nx.Graph, residue_set: frozenset):
    labels       = nx.get_node_attributes(graph, "label")
    label_to_nid = {v: k for k, v in labels.items()}
    nids = [label_to_nid.get(r) for r in residue_set]
    if None in nids:
        return None
    sg = graph.subgraph(nids)
    return nids if nx.is_connected(sg) else None

# Generates a 3D visualization of the network.
def build_figure(graph: nx.Graph, row: pd.Series, rank: int, color: str) -> go.Figure:
    labels    = nx.get_node_attributes(graph, "label")
    positions = nx.get_node_attributes(graph, "pos")

    residue_set = parse_residue_set(row["Residues"])
    sg_nodes    = find_subgraph_nodes(graph, residue_set)

    freq   = row.get("Frequency",          "N/A")
    avg_bc = row.get("Avg_Traffic_BC",     "N/A")
    tv     = row.get("Traffic_Variance",   "N/A")
    spread = row.get("Avg_Spatial_Spread", "N/A")
    shape  = row.get("Shape",              "4-clique")

    found  = sg_nodes is not None

    status_text  = ""
    status_color = ""

    ex, ey, ez = [], [], []
    for u, v in graph.edges():
        pu, pv = positions[u], positions[v]
        ex += [pu[0], pv[0], None]
        ey += [pu[1], pv[1], None]
        ez += [pu[2], pv[2], None]

    all_ids    = list(graph.nodes())
    node_x     = [positions[n][0] for n in all_ids]
    node_y     = [positions[n][1] for n in all_ids]
    node_z     = [positions[n][2] for n in all_ids]
    node_label = [labels[n]       for n in all_ids]

    traces = [
        go.Scatter3d(
            x=ex, y=ey, z=ez,
            mode="lines",
            line=dict(color="rgba(160,160,160,0.18)", width=1),
            hoverinfo="none",
            name="All contacts",
            showlegend=True,
        ),
        go.Scatter3d(
            x=node_x, y=node_y, z=node_z,
            mode="markers",
            marker=dict(size=4, color="rgba(190,190,190,0.45)", line=dict(width=0)),
            text=node_label,
            hovertemplate="<b>%{text}</b><extra></extra>",
            name="All residues",
            showlegend=True,
        ),
    ]

    if found:
        sg = graph.subgraph(sg_nodes)

        hx, hy, hz = [], [], []
        for u, v in sg.edges():
            pu, pv = positions[u], positions[v]
            hx += [pu[0], pv[0], None]
            hy += [pu[1], pv[1], None]
            hz += [pu[2], pv[2], None]

        hnx = [positions[n][0] for n in sg_nodes]
        hny = [positions[n][1] for n in sg_nodes]
        hnz = [positions[n][2] for n in sg_nodes]
        hnt = [labels[n]       for n in sg_nodes]

        traces.append(
            go.Scatter3d(
                x=hx, y=hy, z=hz,
                mode="lines",
                line=dict(color=color, width=7),
                hoverinfo="none",
                name="Subgraph edges",
                showlegend=True,
            )
        )
        traces.append(
            go.Scatter3d(
                x=hnx, y=hny, z=hnz,
                mode="markers+text",
                marker=dict(
                    size=12, color=color,
                    line=dict(color="white", width=1.5),
                    symbol="circle",
                ),
                text=hnt,
                textposition="top center",
                textfont=dict(size=12, color=color, family="Arial Black"),
                hovertemplate="<b>%{text}</b><extra></extra>",
                name="Subgraph residues",
                showlegend=True,
            )
        )

    residue_list = " | ".join(sorted(residue_set))
    info = (
        f"<b style='font-size:14px'>Rank {rank} — {shape}</b><br>"
        f"<span style='color:{color}'>{'█' * 4}</span><br><br>"
        f"<b>Residues:</b><br>{residue_list}<br><br>"
        f"<b>Frequency:</b>  {freq}%<br>"
        f"<b>Avg Traffic BC:</b>  {avg_bc}<br>"
        f"<b>Traffic Variance:</b>  {tv}<br>"
        f"<b>Avg Spatial Spread:</b>  {spread} Å<br>"
        f"<b>Shape:</b>  {shape}"
    )

    fig = go.Figure(data=traces)
    fig.update_layout(
        title=dict(
            text=(
                f"<b>IDP Contact Graph — Frame 1</b><br>"
                f"<sup>Rank {rank}: {residue_list}</sup>"
            ),
            font=dict(size=17, color="#E5E7EB"),
            x=0.5, xanchor="center",
        ),
        paper_bgcolor="#111827",
        scene=dict(
            bgcolor="#111827",
            xaxis=dict(
                backgroundcolor="#1F2937",
                gridcolor="#374151",
                showbackground=True,
                zerolinecolor="#374151",
                title=dict(text="X (Å)", font=dict(color="#9CA3AF")),
                tickfont=dict(color="#9CA3AF")
            ),
            yaxis=dict(
                backgroundcolor="#1F2937",
                gridcolor="#374151",
                showbackground=True,
                zerolinecolor="#374151",
                title=dict(text="Y (Å)", font=dict(color="#9CA3AF")),
                tickfont=dict(color="#9CA3AF")
            ),
            zaxis=dict(
                backgroundcolor="#1F2937",
                gridcolor="#374151",
                showbackground=True,
                zerolinecolor="#374151",
                title=dict(text="Z (Å)", font=dict(color="#9CA3AF")),
                tickfont=dict(color="#9CA3AF")
            ),
        ),
        legend=dict(
            font=dict(color="#E5E7EB"),
            bgcolor="rgba(20,22,34,0.85)",
            bordercolor="#374151",
            borderwidth=1,
            x=0.01, y=0.99,
        ),
        margin=dict(l=0, r=340, t=90, b=0),
        annotations=[
            dict(
                text=info,
                align="left",
                showarrow=False,
                xref="paper", yref="paper",
                x=1.02, y=1.0,
                xanchor="left", yanchor="top",
                bgcolor="rgba(20,22,34,0.92)",
                bordercolor=color,
                borderwidth=2,
                borderpad=14,
                font=dict(size=13, color="#E5E7EB")
            )
        ],
    )
    return fig

# Main execution function to run the script.
def main():
    os.chdir(os.path.dirname(os.path.abspath(__file__)))

    print("\n── Loading top-5 subgraphs ────────────────────────────────────")
    top5 = load_top5(CSV_PATH)
    print(top5[["Residues", "Frequency"]].to_string())

    print("\n── Loading first PDB frame ────────────────────────────────────")
    df_atoms = load_first_frame(PDB_PATH)

    print("\n── Building contact graph ─────────────────────────────────────")
    graph = build_full_graph(df_atoms)

    print("\n── Generating 5 independent figures ───────────────────────────")
    for rank, (idx, row) in enumerate(top5.iterrows(), start=1):
        color    = HIGHLIGHT_COLORS[rank - 1]
        sg_nodes = find_subgraph_nodes(graph, parse_residue_set(row["Residues"]))
        status   = "[FOUND]" if sg_nodes is not None else "[NOT FOUND]"
        print(f"  Rank {rank}: {row['Residues'][:55]}  -  {status}")

        fig      = build_figure(graph, row, rank, color)
        out_path = f"outputs/rank{rank}_subgraph.html"
        fig.write_html(out_path, include_plotlyjs="cdn")
        print(f"           Saved  →  {out_path}")

    print("\n  Done! Open any of the 5 HTML files in your browser.\n")

if __name__ == "__main__":
    main()
