import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os

INPUT_CSV = "outputs/radius_of_gyration.csv"
OUTPUT_PLOT = "outputs/rg_timeseries.png"

# Main execution function to run the script.
def main():
    if not os.path.exists(INPUT_CSV):
        print(f"Error: Could not find {INPUT_CSV}")
        return

    print(f"📈 Loading data from {INPUT_CSV}...")
    df = pd.read_csv(INPUT_CSV)

    window_size = 500
    df['Rg_Smoothed'] = df['Rg'].rolling(window=window_size, center=True).mean()

    plt.figure(figsize=(15, 6))
    sns.set_theme(style="whitegrid")

    plt.plot(df['Frame'], df['Rg'], color='

    plt.plot(df['Frame'], df['Rg_Smoothed'], color='

    plt.title("Protein Conformational Dynamics: Radius of Gyration over Time", fontsize=16, fontweight='bold')
    plt.xlabel("Simulation Time (Frames)", fontsize=13)
    plt.ylabel("Radius of Gyration ($R_g$) [Å]", fontsize=13)
    plt.legend(fontsize=12, loc='upper right')

    mean_rg = df['Rg'].mean()
    min_rg = df['Rg'].min()
    max_rg = df['Rg'].max()
    stats_text = (f"Stats:\n"
                  f"Mean $R_g$: {mean_rg:.2f}\n"
                  f"Min $R_g$: {min_rg:.2f} (Most Compact)\n"
                  f"Max $R_g$: {max_rg:.2f} (Most Extended)")

    plt.annotate(stats_text, xy=(0.02, 0.85), xycoords='axes fraction', 
                 bbox=dict(boxstyle="round,pad=0.5", fc="white", ec="gray", alpha=0.9), fontsize=11)

    os.makedirs(os.path.dirname(OUTPUT_PLOT), exist_ok=True)
    plt.savefig(OUTPUT_PLOT, dpi=300, bbox_inches='tight')
    plt.close()

    print(f"✅ Stunning Time-Series plot saved to: {OUTPUT_PLOT}")

if __name__ == "__main__":
    main()
