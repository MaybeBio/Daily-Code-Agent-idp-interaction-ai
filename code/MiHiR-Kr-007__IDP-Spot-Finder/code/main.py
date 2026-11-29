import os
import glob
import pickle
import multiprocessing
import concurrent.futures

import pandas as pd
from tqdm import tqdm

from src.data_loader_main import stream_pdb_frames, compute_weighted_centroids
from src.graph_builder import build_graph
from src.analyzer_topology import find_target_subgraphs
from src.analyzer_centrality import calculate_betweenness
from src.analyzer_traversal import dfs_smallest_angle
from src.spot_aggregator import evaluate_spots

INPUT_FILE = "data/raw/full.pdb"   
OUTPUT_DIR = "outputs"
CHECKPOINT_DIR = os.path.join(OUTPUT_DIR, "checkpoints")

CHECKPOINT_INTERVAL = 500

# Analyzes a single frame to find subgraphs and calculate their centrality.
def process_single_frame(payload):

    frame_idx, df_atoms = payload

    try:
        if df_atoms.empty:
            return frame_idx, None, None, None

        df_centroids     = compute_weighted_centroids(df_atoms)
        graph            = build_graph(df_centroids, threshold=8.0)
        topo_spots       = find_target_subgraphs(graph)
        centrality_scores = calculate_betweenness(graph)
        traversal_path   = dfs_smallest_angle(graph)

        return frame_idx, topo_spots, centrality_scores, traversal_path

    except Exception as e:
        print(f"\n  Error in frame {frame_idx}: {e}")
        return frame_idx, None, None, None

# Returns the file path for a given checkpoint index.
def _checkpoint_path(last_frame_idx: int) -> str:
    return os.path.join(CHECKPOINT_DIR, f"checkpoint_{last_frame_idx}.pkl")

# Saves the current processing history to a checkpoint file.
def save_checkpoint(last_frame_idx: int,
                    history_topology: list,
                    history_centrality: list,
                    history_traversal: list) -> None:

    os.makedirs(CHECKPOINT_DIR, exist_ok=True)
    path = _checkpoint_path(last_frame_idx)
    data = {
        "last_frame_idx":    last_frame_idx,
        "history_topology":  history_topology,
        "history_centrality": history_centrality,
        "history_traversal": history_traversal,
    }
    tmp_path = path + ".tmp"
    with open(tmp_path, "wb") as f:
        pickle.dump(data, f, protocol=pickle.HIGHEST_PROTOCOL)

    os.replace(tmp_path, path)
    print(f"\n  Checkpoint saved: {path} ({last_frame_idx} frames total)")

# Scans the checkpoint directory and loads the most recent history.
def load_latest_checkpoint():

    if not os.path.isdir(CHECKPOINT_DIR):
        return 0, [], [], []

    files = glob.glob(os.path.join(CHECKPOINT_DIR, "checkpoint_*.pkl"))
    if not files:
        return 0, [], [], []

    def _frame_num(fp):
        try:
            return int(os.path.basename(fp).replace("checkpoint_", "").replace(".pkl", ""))
        except ValueError:
            return -1

    latest = max(files, key=_frame_num)
    print(f"\n  Resuming from checkpoint: {latest}")

    with open(latest, "rb") as f:
        data = pickle.load(f)

    return (
        data["last_frame_idx"],
        data["history_topology"],
        data["history_centrality"],
        data["history_traversal"],
    )

# Main entry point that streams frames and processes them in parallel.
def run_resumable_pipeline(input_file: str = INPUT_FILE,
                           output_dir: str = OUTPUT_DIR) -> None:

    os.makedirs(output_dir, exist_ok=True)

    if not os.path.exists(input_file):
        print(f"File not found: {input_file}")
        return

    start_frame, history_topology, history_centrality, history_traversal = \
        load_latest_checkpoint()

    if start_frame > 0:
        print(f"      Skipping the first {start_frame} frames (already in checkpoint).")
    else:
        print(f"  Starting fresh — no checkpoint found.")

    num_cores  = (multiprocessing.cpu_count() - 2)
    chunk_size = 50 * num_cores        

    print(f"\n  File      : {input_file}")
    print(f"  CPU cores : {num_cores}")
    print(f"  Chunk size: {chunk_size} frames / batch")
    print(f"  Checkpoint: every {CHECKPOINT_INTERVAL} frames\n")

    frame_generator = stream_pdb_frames(input_file)

    frames_skipped = 0
    if start_frame > 0:
        print(f"  Fast-forwarding through {start_frame} already-processed frames …")
        skip_bar = tqdm(total=start_frame, desc="  Skipping", unit="frame")
        for _ in frame_generator:
            frames_skipped += 1
            skip_bar.update(1)
            if frames_skipped >= start_frame:
                break
        skip_bar.close()
        print(f"  Done skipping. Resuming analysis.\n")

    total_processed = start_frame   
    frames_since_checkpoint = 0     

    pbar = tqdm(desc="  Processing", unit="frame", initial=start_frame)

    try:
        while True:

            chunk = []
            for _ in range(chunk_size):
                try:
                    chunk.append(next(frame_generator))
                except StopIteration:
                    break

            if not chunk:
                break   

            with concurrent.futures.ProcessPoolExecutor(max_workers=num_cores) as executor:
                futures = [executor.submit(process_single_frame, item)
                           for item in chunk]

                for future in concurrent.futures.as_completed(futures):
                    frame_idx, topo, cent, trav = future.result()

                    if topo is not None:
                        history_topology.append(topo)
                        history_centrality.append(cent)
                        history_traversal.append(trav)

                    total_processed      += 1
                    frames_since_checkpoint += 1
                    pbar.update(1)

                    if frames_since_checkpoint >= CHECKPOINT_INTERVAL:
                        save_checkpoint(
                            total_processed,
                            history_topology,
                            history_centrality,
                            history_traversal,
                        )
                        frames_since_checkpoint = 0

    except KeyboardInterrupt:

        print("\n\n  Interrupted by user, saving current progress...")
        save_checkpoint(
            total_processed,
            history_topology,
            history_centrality,
            history_traversal,
        )
        print("  You can safely re-run this script to continue from the checkpoint.")
        return

    pbar.close()

    if frames_since_checkpoint > 0:
        save_checkpoint(
            total_processed,
            history_topology,
            history_centrality,
            history_traversal,
        )

    print(f"\n  Finished processing {total_processed} frames total.")
    print("  Aggregating results …\n")

    final_report = evaluate_spots(
        history_topology,
        history_centrality,
        history_traversal,
    )

    if final_report.empty:
        print("  No stable 4-node spots (≥ 50% frequency) were found.")
    else:
        output_path = os.path.join(output_dir, "output.csv")
        final_report.to_csv(output_path, index=False)

        print(f"  Report saved: {output_path}")
        print(f"\n{'─'*60}")
        print("  TOP 5 CANDIDATES")
        print('─'*60)
        print(final_report.head(5).to_string(index=False))
        print('─'*60)

if __name__ == "__main__":

    multiprocessing.freeze_support()
    run_resumable_pipeline()
