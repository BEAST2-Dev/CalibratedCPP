# PhyloData Calibration Forest Constraint Trees

Calibration constraint trees extracted from BEAST2 XML files in the PhyloData repository.
These represent real-world calibration structures used in published phylogenetic analyses.

## Data Pipeline

Starting from 222 BEAST2 XML files downloaded via [phylodata](https://pypi.org/project/phylodata/):

| Stage | Count | Reason |
|-------|-------|--------|
| PhyloData BEAST2 XMLs | 222 | Raw input |
| Files with MRCAPrior calibrations | 157 | 65 have no node-age calibrations |
| After removing single-taxon calibrations | 136 | Tip-dating leaf constraints only |
| After removing tip-dated analyses | 128 | Non-contemporaneous taxa not supported |
| Unique calibration forests | 96 | Deduplicated by calibration structure |
| After removing overlapping calibrations | 93 | Non-nested overlaps are methodologically invalid |

**Filtering details:**
- **Tip-dated analyses**: CalibratedCPP assumes contemporaneous tips
- **Single-taxon calibrations**: These are tip-dating constraints, not clade calibrations
- **Overlapping calibrations**: 3 files (hara-2021, harrington-wn6u, serrano-zc3e) have calibrations with non-nested taxon set overlaps - likely researcher errors in the original XML
- **Multi-gene duplicates**: Automatically deduplicated (same calibration applied to multiple gene trees → keep one)

## Format

Annotated Newick format with BEAST-style metadata:
```
((A,B)[&name=Clade1,dist=LogNormal,M=5.2,S=0.5,offset=33.9],(C,D)[&name=Clade2])[&name=Root];
```

## Benchmark Results

All 93 constraint trees benchmark successfully with CalibratedCoalescentPointProcess.

![](benchmark_analysis_plot.svg)

The complexity score is n + Σ|C_v| + Σk², which adds up the parts of one likelihood evaluation:

- `n`, the number of taxa: the node age density of every internal node.
- `Σ|C_v|` (`clade_taxa`), the number of taxa in each calibrated clade summed over the clades: finding the TMRCA of
  each clade and checking that it is monophyletic.
- `Σk²` (`complexity`), over calibration nodes with k children, where the maximal clades are the children of the full
  taxon set: the recursion in `CladeArrangement.logTotalWeight`.

Fitted to the benchmark with these three parts as covariates:
<!-- start of fit -->
```
time(μs) = 0.011 n + 0.211 Σ|C_v| + 0.094 Σk²      (R² = 0.98 on the log scale)
```
<!-- end of fit -->

**Top 5 by execution time:**
<!-- start of table -->
| File | Taxa n | Calibrations | Σ\|C_v\| | Σk² | Time (μs) |
|------|------|--------------|------|------|-----------|
| trotta-2018-community-a38u_Trotta_PineRockland | 1,080 | 50 | 4,200 | 172 | 1,806 |
| v-2016-new-g4qu_Scleractinia | 1,158 | 8 | 1,752 | 22 | 758 |
| harrington-2024-dispersal-we1f_BEAST_divtimes_set3 | 5,940 | 22 | 978 | 118 | 470 |
| arbour-2021-little-vfxn_percidae_constrained_200_million | 2,097 | 7 | 847 | 11 | 387 |
| imfeld-2024-diversification-i5i3_Certh-phylo | 512 | 6 | 1,032 | 8 | 320 |
<!-- end of table -->
## Usage

Run benchmark:
```bash
java -Xss32m -cp "lib/*:target/classes:target/test-classes" \
    calibratedcpp.SimpleConstraintBenchmark validation/calibratedcpp/phylodata_calibration_forests/
```

Generate plot:
```bash
python validation/calibratedcpp/phylodata_calibration_forests/plot_benchmark.py
```

## Output Files

- `benchmark_results.csv` - Full benchmark results with timing statistics
- `benchmark_analysis_plot.pdf` - Visualization of time vs complexity
- `*.newick` - 93 constraint tree files

## Source

Generated from [calibrated-time-tree-dist](https://github.com/adru001/calibrated-time-tree-dist) analysis.
