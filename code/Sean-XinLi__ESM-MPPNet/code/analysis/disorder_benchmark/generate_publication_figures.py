#!/usr/bin/env python3
"""Create publication figures/tables from precomputed AUC analysis outputs.

This presentation-only script performs no metric calculation or statistical
test.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def save_figure(fig: plt.Figure, output_stem: Path, dpi: int = 600) -> None:
    fig.savefig(output_stem.with_suffix(".png"), dpi=dpi, bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)


def plot_all_auc(metrics: pd.DataFrame, output_dir: Path) -> None:
    data = metrics.sort_values("auc", ascending=False).reset_index(drop=True).copy()
    data["plot_name"] = data["display_name"].fillna(data["model"])
    colors = ["#D55E00" if model == "OUR_MODEL" else "#4472C4" for model in data["model"]]

    fig, ax = plt.subplots(figsize=(10.5, 22))
    y = range(len(data))
    ax.barh(y, data["auc"], height=0.76, color=colors, edgecolor="none")
    ax.set_yticks(list(y))
    ax.set_yticklabels(data["plot_name"], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Residue-level AUC")
    ax.set_ylabel("Prediction method")
    ax.set_xlim(0, 1.04)
    ax.set_title("AUC comparison of ESM-MPPNet and 78 sequence-based prediction methods")
    ax.grid(axis="x", color="#D9D9D9", linewidth=0.6, alpha=0.8)
    ax.set_axisbelow(True)

    esm_index = data.index[data["model"] == "OUR_MODEL"]
    if len(esm_index):
        i = int(esm_index[0])
        ax.annotate(
            f"ESM-MPPNet\nAUC = {data.loc[i, 'auc']:.4f}\nRank = {i + 1}",
            xy=(data.loc[i, "auc"], i), xytext=(0.86, i + 3.5),
            arrowprops={"arrowstyle": "->", "color": "#D55E00", "lw": 1.2},
            ha="left", va="center", fontsize=9,
        )
    ax.legend(handles=[Patch(facecolor="#D55E00", label="ESM-MPPNet"),
                       Patch(facecolor="#4472C4", label="Comparison methods")],
              loc="upper right", frameon=False)
    fig.subplots_adjust(bottom=0.045, left=0.37, right=0.98, top=0.965)
    save_figure(fig, output_dir / "all_79_methods_auc_vertical_bar_chart")


def prepare_statistical_tables(paired: pd.DataFrame, output_dir: Path) -> pd.DataFrame:
    table = paired.copy()
    table = table.rename(columns={
        "baseline": "Predictor",
        "n_reference_proteins": "N reference proteins",
        "n_eligible_proteins": "N eligible proteins",
        "n_missing_proteins": "N missing proteins",
        "missing_rate": "Missing rate",
        "coverage_rate": "Coverage rate",
        "n_sampled_proteins": "N sampled per repeat",
        "full_dataset_baseline_auc": "Full-dataset predictor AUC",
        "full_dataset_esm_auc": "Full-dataset ESM-MPPNet AUC",
        "full_dataset_delta": "Full-dataset Delta AUC",
        "subsample_delta_mean": "Mean subsampled Delta AUC",
        "subsample_delta_std": "SD subsampled Delta AUC",
        "anderson_darling_p": "Anderson-Darling p",
        "statistical_test": "Statistical test",
        "test_statistic": "Test statistic",
        "two_sided_p": "Two-sided p-value",
        "significance": "Significance",
        "comparison_result": "Comparison result",
    })
    columns = [
        "Predictor", "N reference proteins", "N eligible proteins",
        "N missing proteins", "Missing rate", "Coverage rate", "N sampled per repeat",
        "Full-dataset predictor AUC", "Full-dataset ESM-MPPNet AUC",
        "Full-dataset Delta AUC", "Mean subsampled Delta AUC",
        "SD subsampled Delta AUC", "Anderson-Darling p", "Statistical test",
        "Test statistic", "Two-sided p-value", "Significance", "Comparison result",
    ]
    table = table[columns].sort_values("Full-dataset predictor AUC", ascending=False).reset_index(drop=True)
    table.to_csv(output_dir / "paired_auc_statistical_analysis_full.csv", index=False)
    try:
        xlsx_path = output_dir / "paired_auc_statistical_analysis_full.xlsx"
        excel_table = table.copy()
        four_decimal_columns = [
            "Missing rate", "Coverage rate",
            "Full-dataset predictor AUC", "Full-dataset ESM-MPPNet AUC",
            "Full-dataset Delta AUC", "Mean subsampled Delta AUC",
            "SD subsampled Delta AUC", "Test statistic",
        ]
        excel_table[four_decimal_columns] = excel_table[four_decimal_columns].round(4)
        excel_table.to_excel(xlsx_path, index=False)
        from openpyxl import load_workbook
        workbook = load_workbook(xlsx_path)
        worksheet = workbook.active
        header_to_column = {cell.value: cell.column for cell in worksheet[1]}
        for header in four_decimal_columns:
            column = header_to_column[header]
            for row in range(2, worksheet.max_row + 1):
                worksheet.cell(row, column).number_format = "0.0000"
        # Very small p-values must remain distinguishable rather than all
        # appearing as 0.0000, so retain them in four-decimal scientific form.
        for header in ["Anderson-Darling p", "Two-sided p-value"]:
            column = header_to_column[header]
            for row in range(2, worksheet.max_row + 1):
                worksheet.cell(row, column).number_format = "0.0000E+00"
        worksheet.freeze_panes = "A2"
        worksheet.auto_filter.ref = worksheet.dimensions
        workbook.save(xlsx_path)
    except ImportError:
        print("Warning: openpyxl is unavailable; XLSX output was skipped.")
    return table


def render_statistical_table(display: pd.DataFrame, output_dir: Path, stem: str,
                             title: str, figure_height: float, dpi: int = 600,
                             font_size: float = 8.5) -> None:
    display_rows = []
    for _, row in display.iterrows():
        display_rows.append([
            row["Predictor"], f"{int(row['N eligible proteins'])}",
            f"{row['Missing rate']:.2%}",
            f"{int(row['N sampled per repeat'])}",
            f"{row['Full-dataset predictor AUC']:.4f}",
            f"{row['Full-dataset ESM-MPPNet AUC']:.4f}",
            f"{row['Full-dataset Delta AUC']:+.4f}",
            f"{row['Anderson-Darling p']:.3g}", row["Statistical test"],
            f"{row['Two-sided p-value']:.3g}", row["Significance"],
            row["Comparison result"],
        ])
    headers = ["Predictor", "N eligible", "Missing rate", "N sampled", "Predictor AUC", "ESM AUC",
               "Delta", "AD p", "Test", "p-value", "Sig.", "Conclusion"]
    pd.DataFrame(display_rows, columns=headers).to_csv(
        output_dir / f"{stem}.csv", index=False
    )

    fig, ax = plt.subplots(figsize=(19, figure_height))
    ax.axis("off")
    table_artist = ax.table(cellText=display_rows, colLabels=headers, cellLoc="center",
                            bbox=[0, 0, 1, 0.96],
                            colWidths=[0.17, 0.055, 0.065, 0.055, 0.07, 0.07, 0.06,
                                       0.065, 0.11, 0.07, 0.05, 0.18])
    table_artist.auto_set_font_size(False)
    table_artist.set_fontsize(font_size)
    table_artist.scale(1, 1.55)
    for (row, col), cell in table_artist.get_celld().items():
        cell.set_edgecolor("#BFBFBF")
        cell.set_linewidth(0.5)
        if row == 0:
            cell.set_facecolor("#D9E2F3")
            cell.set_text_props(weight="bold")
        elif row % 2 == 0:
            cell.set_facecolor("#F4F6F8")
    ax.set_title(title, pad=12, fontsize=11)
    fig.tight_layout()
    save_figure(fig, output_dir / stem, dpi=dpi)


def plot_statistical_tables(table: pd.DataFrame, metrics: pd.DataFrame, output_dir: Path) -> None:
    """Render tables already ranked by full paired-dataset baseline AUC."""
    del metrics
    ranked = table.sort_values("Full-dataset predictor AUC", ascending=False).reset_index(drop=True)

    render_statistical_table(
        ranked.head(10), output_dir,
        "top_10_paired_auc_statistical_table",
        "Repeated protein-subsampling AUC analysis for the top 10 comparison methods",
        4.3,
    )
    render_statistical_table(
        ranked, output_dir,
        "all_78_paired_auc_statistical_table",
        "Complete repeated protein-subsampling AUC analysis (78 comparison methods)",
        25.5,
        300,
        7.2,
    )


def write_summary(paired: pd.DataFrame, output_dir: Path) -> None:
    counts = paired["comparison_result"].value_counts()
    summary = pd.DataFrame([
        ["Total comparisons", len(paired)],
        ["ESM-MPPNet significantly better", counts.get("ESM-MPPNet significantly better", 0)],
        ["Baseline significantly better", counts.get("Baseline significantly better", 0)],
        ["No significant difference", counts.get("No significant difference", 0)],
    ], columns=["Category", "Count"])
    summary.to_csv(output_dir / "statistical_comparison_counts.csv", index=False)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, default=Path("statistical_analysis_results"))
    parser.add_argument("--output-dir", type=Path, default=Path("publication_figures"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    metrics_path = args.results_dir / "all_model_metrics.csv"
    paired_path = args.results_dir / "paired_auc_summary.csv"
    if not metrics_path.exists() or not paired_path.exists():
        raise SystemExit(f"Required result files were not found in {args.results_dir}")

    metrics = pd.read_csv(metrics_path)
    paired = pd.read_csv(paired_path)
    if len(metrics) != 79:
        print(f"Warning: expected 79 methods, found {len(metrics)}")
    if len(paired) != 78:
        print(f"Warning: expected 78 paired comparisons, found {len(paired)}")

    configure_style()
    plot_all_auc(metrics, args.output_dir)
    full_table = prepare_statistical_tables(paired, args.output_dir)
    plot_statistical_tables(full_table, metrics, args.output_dir)
    write_summary(paired, args.output_dir)
    print(f"Publication outputs written to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
