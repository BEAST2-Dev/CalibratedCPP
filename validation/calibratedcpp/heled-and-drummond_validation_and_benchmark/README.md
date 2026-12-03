# Likelihood Benchmark and Validation

We benchmark the computation time for the likelihood calculation of a single fully balanced tree with 128 leaves as we increase the number of cherries for which we want to condition the age, up to all 64 cherries in the tree. The time is compared with the [Heled and Drummond (2015)](https://doi.org/10.1093/sysbio/syu089) implementation of the 'Calibrated Birth-Death process' for up to 6 cherries, beyond which it is too slow to run.

We also validate the likelihood computation by comparing log-likelihood values for a fixed tree varying the birth-rate with both the Heled and Drummond and Calibrated CPP likelihood implementations.

## Results

**Likelihood Benchmark: CPP v Heled and Drummond**
<!-- start table -->

| Number of Calibrations | Time (μs) Calibrated CPP | Time (μs) Heled & Drummond |
|---:|---:|---:|
| 1 | 1.98 | 6.43 |
| 2 | 2.68 | 226.90 |
| 3 | 3.45 | 9,790.51 |
| 4 | 4.48 | 347,333.36 |
| 5 | 5.24 | 10,986,474.31 |
| 6 | 6.32 | 272,975,449.93 |
| 8 | 9.28 | – |
| 12 | 15.18 | – |
| 16 | 23.25 | – |
| 24 | 45.90 | – |
| 32 | 75.61 | – |
| 48 | 160.08 | – |
| 64 | 201.73 | – |

<!-- end table -->

**Benchmark and Validation Plot**
![](./combined_plot.png)

## Usage

Run benchmark (takes approximately 50 minutes):
```bash
MAVEN_OPTS="-Xss32m" mvn -pl calibratedcpp-beast test-compile exec:java \
  -Dexec.mainClass=calibratedcpp.LikelihoodBenchmark \
  -Dexec.classpathScope=test
```

Run validation:
```bash
mvn -pl calibratedcpp-beast test \
  -Dtest=CalibratedCoalescentPointProcessTest#heledAndDrummondComparison
```

Generate plot:
```bash
python validation/calibratedcpp/heled-and-drummond_validation_and_benchmark/plot_output.py
```

## Output Files

 - [`benchmark_results.csv`](benchmark_results.csv).
 - [`validation_results.csv`](validation_results.csv).
 - [`combined_plot.png`](./combined_plot.png).
