# Topological IDP Dynamics

## Overview
This repository contains a computational pipeline for the topological analysis of Intrinsically Disordered Proteins (IDPs). The software is designed to mathematically isolate and characterize topologically stable interaction hubs from extensive Molecular Dynamics (MD) simulation trajectories using spatial graph theory.

## Computational Methodology
The structural dynamics of IDPs are modeled by abstracting molecular interactions into an undirected spatial graph, $G=(V,E)$. Nodes correspond to the mass-weighted centroids of individual amino acid residues, and edges are assigned between nodes with a physical Euclidean distance of ≤ 8.0 Å. 

The pipeline conducts topological motif detection to identify specific dense subgraphs (e.g., 4-cliques and kite structures). Graph centrality metrics, specifically normalized Betweenness Centrality, are computed to evaluate the allosteric importance of these motifs. Spatial dispersion of the interaction hubs is further assessed using a custom angle-guided Depth-First Search (DFS) algorithm.

To handle the scale of multi-frame MD datasets, the architecture utilizes multi-core batch processing alongside an atomic checkpointing system for fault tolerance and process resumability.

## Results and Structural Classification
The analysis successfully distinguishes thermodynamic noise from persistent structural patterns, isolating "Super-Spots" that occur in >50% of simulation frames. 

Identified topological hubs are prioritized based on temporal frequency, network traffic intensity, traffic variance, and spatial compactness. Subsequent K-Means clustering classifies these hubs into three distinct functional groups:
1. Stable Core Anchors
2. Structural Highways
3. Flexible Periphery

## Repository Structure
- `src/`: Core logic and algorithmic implementations (data parsing, graph construction, topological scanning, and traversals).
- `analysis/`: Analytical scripts for structural metric calculation (e.g., Radius of Gyration), K-Means clustering, and data visualization.
- `data/`: Storage for dataset files (ignored in version control). Raw trajectories should be placed in `data/raw/`.
- `outputs/`: Output directory for generated CSV reports, checkpoints, and visual metrics.
- `tests/`: Framework for unit and integration testing.
- `main.py`: Entry point for the parallelized simulation analysis pipeline.

## Usage

### 1. Environment Setup
It is recommended to use a virtual environment to manage dependencies:
```bash
python -m venv .venv
source .venv/bin/activate  # On Windows, use `.venv\Scripts\activate`
pip install -r requirements.txt
```

### 2. Dataset Preparation
Due to file size constraints, raw Molecular Dynamics trajectory files are not included in this repository. 
1. Obtain the `.pdb` trajectory file (e.g., `big_data.pdb`).
2. Place the file inside the `data/raw/` directory.
3. If your filename differs, update the `INPUT_FILE` variable in `main.py` accordingly.

### 3. Execution
To execute the primary parallelized pipeline:
```bash
python main.py
```
This will automatically generate analysis reports and save them to the `outputs/` directory.
