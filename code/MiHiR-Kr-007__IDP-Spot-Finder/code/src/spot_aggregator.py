import pandas as pd
import numpy as np

# Compiles all findings and filters the most frequent interaction hubs.
def evaluate_spots(topology_history, centrality_history, traversal_history):

    total_frames = len(topology_history)
    if total_frames == 0:
        return pd.DataFrame()

    spot_tracker = {} 

    for frame_idx, topo_dict in enumerate(topology_history):
        for shape_type in ['4-clique', 'kite']:
            for spot in topo_dict.get(shape_type, []):
                if spot not in spot_tracker:
                    spot_tracker[spot] = {
                        'appearances': 0,
                        'best_shape': shape_type,
                        'bc_scores': [],
                        'dfs_spreads': []
                    }
                spot_tracker[spot]['appearances'] += 1

                if shape_type == '4-clique':
                    spot_tracker[spot]['best_shape'] = '4-clique'

    results = []

    for spot, data in spot_tracker.items():

        freq_ratio = data['appearances'] / total_frames
        if freq_ratio < 0.5:
            continue

        bc_frame_averages = []
        dfs_frame_spreads = []

        for i in range(total_frames):

            frame_bc = centrality_history[i]

            spot_bcs = [frame_bc.get(node, 0.0) for node in spot]
            bc_frame_averages.append(np.mean(spot_bcs))

            frame_dfs = traversal_history[i]
            indices = []
            for node in spot:
                try:
                    indices.append(frame_dfs.index(node))
                except ValueError:
                    pass

            if len(indices) == 4:

                spread = max(indices) - min(indices)
                dfs_frame_spreads.append(spread)

        avg_bc = np.mean(bc_frame_averages)
        var_bc = np.var(bc_frame_averages) if len(bc_frame_averages) > 1 else 0.0
        avg_spread = np.mean(dfs_frame_spreads) if dfs_frame_spreads else np.nan

        results.append({
            'Residues': " | ".join(spot),
            'Shape': data['best_shape'],
            'Frequency': round(freq_ratio * 100, 2),
            'Avg_Traffic_BC': round(avg_bc, 4),
            'Traffic_Variance': round(var_bc, 6),
            'Avg_Spatial_Spread': round(avg_spread, 2)
        })

    df = pd.DataFrame(results)
    if not df.empty:

        df = df.sort_values(
            by=['Frequency', 'Avg_Traffic_BC', 'Traffic_Variance', 'Avg_Spatial_Spread'],
            ascending=[False, False, True, True]
        ).reset_index(drop=True)

    return df

if __name__ == "__main__":
    print("spot_aggregator.py is working")
