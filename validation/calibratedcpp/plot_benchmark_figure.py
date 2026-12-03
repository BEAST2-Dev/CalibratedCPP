#!/usr/bin/env python3
"""
Draw the manuscript's benchmark figure as one multipanel plot, benchmark_figure.pdf:
  A  Calibrated CPP against Heled & Drummond      heled-and-drummond_validation_and_benchmark/benchmark_results.csv
  B  scaling with the number of leaves            heled-and-drummond_validation_and_benchmark/scaling_benchmark.csv
  C  93 calibration forests, complexity score     phylodata_calibration_forests/benchmark_results.csv
  D  93 calibration forests, fitted time          (same file)
The panels are drawn by the plotting scripts in those two folders.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE / "heled-and-drummond_validation_and_benchmark"), str(HERE / "phylodata_calibration_forests")]

import plot_benchmark
import plot_output
import plot_scaling_benchmark

plt.rcParams.update({"font.size": 11, "axes.labelsize": 12, "legend.fontsize": 10, "pdf.fonttype": 42})

fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), layout="constrained")
fig.get_layout_engine().set(w_pad=0.1, h_pad=0.1)

plot_output.draw_benchmark(axes[0, 0], pd.read_csv(plot_output.BENCH_CSV))
plot_scaling_benchmark.draw_scaling(axes[0, 1])
forests = plot_benchmark.load_results()
plot_benchmark.draw_forests(axes[1], forests, plot_benchmark.fit_time(forests)[1])

# One look for all panels
axes[0, 0].set_ylabel("Average time (μs)")
axes[0, 1].set_ylabel("Average time (μs)")
axes[0, 1].set_xticks([10, 100, 1000, 10000])
for ax, letter in zip(axes.flat, "ABCD"):
    ax.grid(False, which="both")
    ax.grid(True, which="major", linestyle="-", linewidth=0.8, alpha=0.3)
    ax.set_axisbelow(True)
    ax.set_title(letter, loc="left", fontsize=18, fontweight="bold", x=-0.13)

out = HERE / "benchmark_figure.pdf"
fig.savefig(out)
print(f"Saved: {out}")
