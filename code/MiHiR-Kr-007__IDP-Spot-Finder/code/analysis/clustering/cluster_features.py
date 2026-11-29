import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

INPUT_CSV = "outputs/new.csv"
OUTPUT_DIR = "outputs/clustering_results"

# Main execution function to run the script.
def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    print(f"📊 Loading data from {INPUT_CSV}...")

    if not os.path.exists(INPUT_CSV):
        print(f"Error: {INPUT_CSV} not found!")
        return

    df = pd.read_csv(INPUT_CSV)

    if 'Frequency' in df.columns and df['Frequency'].dtype == object:
        df['Frequency'] = df['Frequency'].str.rstrip('%').astype(float)

    features = ['Frequency', 'Avg_Traffic_BC', 'Traffic_Variance', 'Avg_Spatial_Spread']

    missing = [f for f in features if f not in df.columns]
    if missing:
        print(f"Error: Missing features {missing}. Available: {df.columns.tolist()}")
        return

    X = df[features].copy()

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    k = 3 
    print(f"🧠 Running K-Means clustering with K={k}...")
    kmeans = KMeans(n_clusters=k, random_state=42, n_init=10)
    clusters = kmeans.fit_predict(X_scaled)
    df['Cluster'] = clusters

    output_csv = os.path.join(OUTPUT_DIR, "clustered_spots.csv")
    df.to_csv(output_csv, index=False)
    print(f"✅ Saved clustered dataset to: {output_csv}")

    sns.set_theme(style="whitegrid")
    colors = ['
    sns.set_palette(sns.color_palette(colors))

    print("🎨 Generating visual artifacts...")

    pair_df = df[features + ['Cluster']].copy()
    pair_df['Cluster'] = pair_df['Cluster'].map({0: 'Group A', 1: 'Group B', 2: 'Group C'})
    g = sns.pairplot(pair_df, hue='Cluster', corner=True, diag_kind='kde')
    g.fig.suptitle("Feature Interactions by Residue Cluster", y=1.02, fontsize=16, fontweight='bold')
    plt.savefig(os.path.join(OUTPUT_DIR, "01_pairplot.png"), dpi=300, bbox_inches='tight')
    plt.close()
    print("   -> 01_pairplot.png created.")

    pca = PCA(n_components=2)
    X_pca = pca.fit_transform(X_scaled)
    df['PCA1'] = X_pca[:, 0]
    df['PCA2'] = X_pca[:, 1]

    plt.figure(figsize=(10, 8))
    sns.scatterplot(x='PCA1', y='PCA2', hue='Cluster', palette=colors, data=df, s=120, alpha=0.8, edgecolor='black')
    plt.title("2D PCA Projection of Residue Clusters", fontsize=16, fontweight='bold')
    plt.xlabel(f"Principal Component 1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
    plt.ylabel(f"Principal Component 2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
    plt.legend(title='Cluster', title_fontsize='13', fontsize='12')
    plt.savefig(os.path.join(OUTPUT_DIR, "02_pca_scatter.png"), dpi=300, bbox_inches='tight')
    plt.close()
    print("   -> 02_pca_scatter.png created.")

    centers_scaled = pd.DataFrame(kmeans.cluster_centers_, columns=features)
    centers_scaled['Cluster'] = ['Group A', 'Group B', 'Group C']
    centers_melted = centers_scaled.melt(id_vars='Cluster', var_name='Feature', value_name='Standardized Score')

    plt.figure(figsize=(12, 6))
    sns.barplot(x='Feature', y='Standardized Score', hue='Cluster', palette=colors, data=centers_melted)
    plt.title("Cluster Characteristics (Standardized Averages)", fontsize=16, fontweight='bold')
    plt.xticks(rotation=15, fontsize=12)
    plt.axhline(0, color='black', linewidth=1)
    plt.legend(title='Cluster', loc='upper right')
    plt.savefig(os.path.join(OUTPUT_DIR, "03_cluster_profiles.png"), dpi=300, bbox_inches='tight')
    plt.close()
    print("   -> 03_cluster_profiles.png created.")

    print("\n🎉 All done! You can find your stunning visuals in the 'outputs/clustering_results' folder!")

if __name__ == "__main__":
    main()
