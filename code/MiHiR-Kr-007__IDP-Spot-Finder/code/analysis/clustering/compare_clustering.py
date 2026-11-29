import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans, DBSCAN, AgglomerativeClustering
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
import scipy.cluster.hierarchy as sch

INPUT_CSV = "outputs/new.csv"
OUTPUT_DIR = "outputs/clustering_comparison"
os.makedirs(OUTPUT_DIR, exist_ok=True)

# Main execution function to run the script.
def main():
    print(f"📊 Loading data from {INPUT_CSV}...")
    if not os.path.exists(INPUT_CSV):
        print(f"Error: {INPUT_CSV} not found!")
        return

    df = pd.read_csv(INPUT_CSV)

    if 'Frequency' in df.columns and df['Frequency'].dtype == object:
        df['Frequency'] = df['Frequency'].str.rstrip('%').astype(float)

    features = ['Frequency', 'Avg_Traffic_BC', 'Traffic_Variance', 'Avg_Spatial_Spread']
    X = df[features].copy()

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    print("🧠 Running Multiple Clustering Algorithms...")

    kmeans = KMeans(n_clusters=3, random_state=42, n_init=10)
    df['KMeans_Cluster'] = kmeans.fit_predict(X_scaled)
    sil_kmeans = silhouette_score(X_scaled, df['KMeans_Cluster'])

    hierarchical = AgglomerativeClustering(n_clusters=3)
    df['Hier_Cluster'] = hierarchical.fit_predict(X_scaled)
    sil_hier = silhouette_score(X_scaled, df['Hier_Cluster'])

    dbscan = DBSCAN(eps=1.5, min_samples=3) 
    df['DBSCAN_Cluster'] = dbscan.fit_predict(X_scaled)

    n_clusters_dbscan = len(set(df['DBSCAN_Cluster'])) - (1 if -1 in df['DBSCAN_Cluster'].values else 0)
    if n_clusters_dbscan > 1:

        mask = df['DBSCAN_Cluster'] != -1
        if sum(mask) > 0 and len(set(df.loc[mask, 'DBSCAN_Cluster'])) > 1:
             sil_dbscan = silhouette_score(X_scaled[mask], df.loc[mask, 'DBSCAN_Cluster'])
        else:
             sil_dbscan = -1
    else:
        sil_dbscan = -1 

    print("\n--- Clustering Performance (Silhouette Score) ---")
    print("Higher score is better (closer to 1.0 means clusters are well separated)")
    print(f"K-Means:      {sil_kmeans:.3f}")
    print(f"Hierarchical: {sil_hier:.3f}")
    if sil_dbscan != -1:
        print(f"DBSCAN:       {sil_dbscan:.3f} (excluding noise)")
    else:
        print("DBSCAN:       N/A (Did not find distinct multiple clusters with current eps)")

    pca = PCA(n_components=2)
    X_pca = pca.fit_transform(X_scaled)
    df['PCA1'] = X_pca[:, 0]
    df['PCA2'] = X_pca[:, 1]

    print("\n🎨 Generating Comparison Visualizations...")
    sns.set_theme(style="whitegrid")

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))

    sns.scatterplot(ax=axes[0], x='PCA1', y='PCA2', hue='KMeans_Cluster', palette='Set1', data=df, s=120, edgecolor='black')
    axes[0].set_title(f"K-Means\n(Silhouette: {sil_kmeans:.2f})", fontsize=14, fontweight='bold')
    axes[0].legend(title='Cluster')

    sns.scatterplot(ax=axes[1], x='PCA1', y='PCA2', hue='Hier_Cluster', palette='Set2', data=df, s=120, edgecolor='black')
    axes[1].set_title(f"Hierarchical Clustering\n(Silhouette: {sil_hier:.2f})", fontsize=14, fontweight='bold')
    axes[1].legend(title='Cluster')

    unique_dbscan = sorted(list(set(df['DBSCAN_Cluster'])))
    db_colors = ['black' if c == -1 else sns.color_palette("Set3")[i] for i, c in enumerate(unique_dbscan)]
    sns.scatterplot(ax=axes[2], x='PCA1', y='PCA2', hue='DBSCAN_Cluster', palette=db_colors, data=df, s=120, edgecolor='black')
    axes[2].set_title(f"DBSCAN\n(Black = Noise/Outliers)", fontsize=14, fontweight='bold')
    axes[2].legend(title='Cluster')

    plt.suptitle("Comparison of Clustering Algorithms on Protein Features", y=1.05, fontsize=18, fontweight='bold')
    plt.tight_layout()
    plt.savefig(os.path.join(OUTPUT_DIR, "01_algorithm_comparison.png"), dpi=300, bbox_inches='tight')
    plt.close()
    print("   -> 01_algorithm_comparison.png created.")

    plt.figure(figsize=(12, 7))
    plt.title("Hierarchical Clustering Dendrogram (Evolutionary Tree of Spots)", fontsize=16, fontweight='bold')
    dendrogram = sch.dendrogram(sch.linkage(X_scaled, method='ward'))
    plt.xlabel("Data Points (Spots)", fontsize=12)
    plt.ylabel("Euclidean Distance", fontsize=12)
    plt.savefig(os.path.join(OUTPUT_DIR, "02_hierarchical_dendrogram.png"), dpi=300, bbox_inches='tight')
    plt.close()
    print("   -> 02_hierarchical_dendrogram.png created.")

    df.to_csv(os.path.join(OUTPUT_DIR, "all_clustering_results.csv"), index=False)
    print("   -> all_clustering_results.csv created.")

    print("\n🎉 Done! All comparisons are saved in 'outputs/clustering_comparison/'")

if __name__ == "__main__":
    main()
