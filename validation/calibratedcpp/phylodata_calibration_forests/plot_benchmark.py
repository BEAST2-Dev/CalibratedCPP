#!/usr/bin/env python3
"""
Plot benchmark results from CalibratedCPP constraint tree benchmarks
and replace the fitted model and table in README.md.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import nnls
from pathlib import Path

# Use script directory for relative paths
SCRIPT_DIR = Path(__file__).parent
CSV_PATH = SCRIPT_DIR / "benchmark_results.csv"
PLOT_PATH = SCRIPT_DIR / "benchmark_analysis_plot.pdf"
README_PATH = SCRIPT_DIR / "README.md"


def fit_time(df):
    """
    Nonnegative least squares of time on the three parts of the likelihood's cost, minimising the relative
    error because the times span three orders of magnitude. Returns the coefficients, the predicted times
    and R² on the log scale.
    """
    X = df[['taxa', 'clade_taxa', 'complexity']].to_numpy(float)
    y = df['p50_us'].to_numpy()
    coeffs, _ = nnls(X / y[:, None], np.ones(len(y)))
    pred = X @ coeffs
    r2 = 1 - np.sum((np.log(y) - np.log(pred))**2) / np.sum((np.log(y) - np.log(y).mean())**2)
    return coeffs, pred, r2


def update_readme(coeffs, r2, top_df):
    if not README_PATH.exists():
        return

    content = README_PATH.read_text(encoding='utf-8')

    fit_start, fit_end = "<!-- start of fit -->", "<!-- end of fit -->"
    a, b, c = coeffs
    content = (content[:content.index(fit_start) + len(fit_start)]
               + f"\n```\ntime(μs) = {a:.3f} n + {b:.3f} Σ|C_v| + {c:.3f} Σk²      (R² = {r2:.2f} on the log scale)\n```\n"
               + content[content.index(fit_end):])

    table_header = "| File | Taxa n | Calibrations | Σ\\|C_v\\| | Σk² | Time (μs) |"
    table_divider = "|------|------|--------------|------|------|-----------|"
    rows = [f"| {str(row['file']).replace('.newick', '')} | {int(row['taxa']):,} | {int(row['calibrations'])} | {int(row['clade_taxa']):,} | {int(row['complexity']):,} | {row['p50_us']:,.0f} |" for _, row in top_df.iterrows()]
    new_table_body = f"{table_header}\n{table_divider}\n" + "\n".join(rows)

    start_anchor = "<!-- start of table -->"
    end_anchor = "<!-- end of table -->"
    start_idx = content.find(start_anchor)
    end_idx = content.find(end_anchor)

    if start_idx != -1 and end_idx != -1:
        prefix = content[:start_idx + len(start_anchor)]
        suffix = content[end_idx:]
        README_PATH.write_text(f"{prefix}\n{new_table_body}\n{suffix}", encoding='utf-8')
        print(f"Successfully updated: {README_PATH}")
    else:
        print(f"Error: Could not find '{start_anchor}' or '{end_anchor}' in README.")


def load_results():
    df = pd.read_csv(CSV_PATH)
    df = df[df['error'].isna() | (df['error'] == '')].copy()
    df['score'] = df['taxa'] + df['clade_taxa'] + df['complexity']
    return df


def draw_forests(axes, df, pred):
    """Time against the complexity score (left) and against the fitted time (right)."""
    axes[0].scatter(df['score'], df['p50_us'], alpha=0.6, s=40)
    axes[0].set_xlabel(r'Complexity score $n+\sum_v |v|+\sum_v |ch(v)|^2$')

    # Fitted with the number of taxa, the taxa in calibrated clades and the recursion as covariates
    axes[1].scatter(pred, df['p50_us'], alpha=0.6, s=40)
    lim = [min(pred.min(), df['p50_us'].min()), max(pred.max(), df['p50_us'].max())]
    axes[1].plot(lim, lim, 'r--', linewidth=1.5, label='Fitted = measured')
    axes[1].set_xlabel('Fitted time (μs)')
    axes[1].legend()

    for ax in axes:
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_ylabel('Median time (μs)')
        ax.grid(True, alpha=0.3)


def main():
    df = load_results()
    print(f"Successful benchmarks: {len(df)}")

    coeffs, pred, r2 = fit_time(df)
    print(f"time(us) = {coeffs[0]:.4f}*taxa + {coeffs[1]:.4f}*clade_taxa + {coeffs[2]:.4f}*complexity, log-scale R2 = {r2:.3f}")

    # Create figure
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    draw_forests(axes, df, pred)
    plt.tight_layout()
    plt.savefig(PLOT_PATH.with_suffix('.svg'))   # shown in the README
    plt.savefig(PLOT_PATH)
    print(f"Saved: {PLOT_PATH}")

    # Prepare Top 5 and update README
    top_5 = df.sort_values(by='p50_us', ascending=False).head(5)
    update_readme(coeffs, r2, top_5)


if __name__ == "__main__":
    main()
