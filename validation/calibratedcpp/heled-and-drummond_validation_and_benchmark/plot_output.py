#!/usr/bin/env python3
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# 1. Setup Relative Paths
SCRIPT_DIR = Path(__file__).parent
BENCH_CSV = SCRIPT_DIR / "benchmark_results.csv"
COMP_CSV = SCRIPT_DIR / "validation_results.csv"
README_PATH = SCRIPT_DIR / "README.md"

# Define separate output paths as PDFs
PLOT_BENCH_PATH = SCRIPT_DIR / "benchmark_plot.pdf"
PLOT_COMP_PATH = SCRIPT_DIR / "validation_plot.pdf"
PLOT_COMBINED_PATH = SCRIPT_DIR / "combined_plot.pdf"

# Style configuration
COLORS = {"Calibrated CPP": "black", "Heled & Drummond": "red"}

def update_readme(df):
    if not README_PATH.exists():
        return

    content = README_PATH.read_text(encoding='utf-8')

    # 1. Clean and Prepare Data
    df_clean = df[['Benchmark', 'Param: nCalibrations', 'Score']].copy()
    df_clean['Benchmark'] = df_clean['Benchmark'].apply(
        lambda x: "Calibrated CPP" if "measureCPP" in x else "Heled & Drummond"
    )

    # 2. One row per number of calibrations; Heled & Drummond is only run up to 6
    pivot_df = df_clean.pivot(index='Param: nCalibrations', columns='Benchmark', values='Score')
    cell = lambda x: "–" if pd.isna(x) else f"{x:,.2f}"
    md_table = "\n".join(
        ["| Number of Calibrations | Time (μs) Calibrated CPP | Time (μs) Heled & Drummond |", "|---:|---:|---:|"]
        + [f"| {k} | {cell(r['Calibrated CPP'])} | {cell(r['Heled & Drummond'])} |" for k, r in pivot_df.iterrows()])

    # 4. Slice and Stitch
    start_anchor = "<!-- start table -->"
    end_anchor = "<!-- end table -->"
    start_idx = content.find(start_anchor)
    end_idx = content.find(end_anchor)

    if start_idx != -1 and end_idx != -1:
        prefix = content[:start_idx + len(start_anchor)]
        suffix = content[end_idx:]
        new_content = f"{prefix}\n\n{md_table}\n\n{suffix}"
        README_PATH.write_text(new_content, encoding='utf-8')
        print("README.md table updated with integer calibrations.")

def draw_benchmark(ax, df_bench):
    """Plot 1: Benchmark (Time) onto the given axis."""
    for label, group in df_bench.groupby('Benchmark'):
        name = "Calibrated CPP" if "measureCPP" in label else "Heled & Drummond"
        ax.plot(group['Param: nCalibrations'], group['Score'],
                label=name, color=COLORS[name], marker='o', linewidth=1.5)

    ax.set_xscale('log', base=2)
    ax.set_yscale('log')
    ax.set_xticks([1, 2, 4, 8, 16, 32, 64])
    ax.xaxis.set_major_formatter('{x:.0f}')
    ax.set_xlabel('Number of non-nested calibrations (k)')
    ax.set_ylabel('Time (μs)')
    # ax.set_title('Likelihood Calculation Time')
    ax.grid(True, alpha=0.3)
    ax.legend(loc='best', frameon=True)

def draw_validation(ax, df_comp):
    """Plot 2: Likelihood (Validation) onto the given axis."""
    ax.plot(df_comp['BirthRate'], df_comp['HeledAndDrummond_LogLikelihood'],
            color=COLORS["Heled & Drummond"], label="Heled & Drummond", linewidth=1.5)
    ax.scatter(df_comp['BirthRate'], df_comp['CPP_LogLikelihood'],
               color=COLORS["Calibrated CPP"], label="Calibrated CPP", s=20, zorder=3)

    ax.set_xlabel('Birth-rate')
    ax.set_ylabel('Log-likelihood')
    ax.set_title('Likelihood Validation')
    ax.grid(True, alpha=0.3)
    ax.legend(loc='best', frameon=True)

def main():
    if not BENCH_CSV.exists() or not COMP_CSV.exists():
        print("Error: Required CSV files are missing.")
        return

    # Load Data
    df_bench = pd.read_csv(BENCH_CSV)
    df_comp = pd.read_csv(COMP_CSV)

    # ==========================================
    # Plot 1: Benchmark (Time) — individual
    # ==========================================
    fig1, ax1 = plt.subplots(figsize=(6, 5))
    draw_benchmark(ax1, df_bench)
    fig1.tight_layout()
    # Save as PDF (dpi is ignored for vector graphics like PDFs, but safe to leave)
    fig1.savefig(PLOT_BENCH_PATH)
    plt.close(fig1)
    print(f"Benchmark plot saved to {PLOT_BENCH_PATH}")

    # ==========================================
    # Plot 2: Likelihood (Validation) — individual
    # ==========================================
    fig2, ax2 = plt.subplots(figsize=(6, 5))
    draw_validation(ax2, df_comp)
    fig2.tight_layout()
    fig2.savefig(PLOT_COMP_PATH)
    plt.close(fig2)
    print(f"Validation plot saved to {PLOT_COMP_PATH}")

    # ==========================================
    # Combined: both plots side by side
    # ==========================================
    fig3, (ax3a, ax3b) = plt.subplots(1, 2, figsize=(12, 5))
    draw_benchmark(ax3a, df_bench)
    draw_validation(ax3b, df_comp)
    fig3.tight_layout()
    fig3.savefig(PLOT_COMBINED_PATH)
    fig3.savefig(PLOT_COMBINED_PATH.with_suffix('.png'), dpi=150)   # shown in the README
    plt.close(fig3)
    print(f"Combined plot saved to {PLOT_COMBINED_PATH}")

    # Update Readme
    update_readme(df_bench)

if __name__ == "__main__":
    main()