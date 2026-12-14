# The Calibrated Coalescent Point Process
[![CI](https://github.com/BEAST2-Dev/CalibratedCPP/actions/workflows/ci-publish.yml/badge.svg)](https://github.com/BEAST2-Dev/CalibratedCPP/actions/workflows/ci-publish.yml)

This is an implementation of the Calibrated Coalescent Point Process (Calibrated CPP) in BEAST3.

The CPP is a model of ultrametric trees where node ages are i.i.d. random variables. This captures a general class of birth-death processes with time-dependent birth and death rates (as in BDSKY) and age dependent death rates.
- Individuals die at some rate $\mu(x,t)$ that depends on the age of the individual $x$ and the time $t$.
- Individuals give birth to new individuals at a rate $\lambda(t)$ depending only on time.

[Lambert and Stadler (2012)](https://doi.org/10.1016/j.tpb.2013.10.002) show that these models give a uniform distribution over ranked labelled (or oriented) tree topologies, and that the node ages are i.i.d. random variables. The node age density where $\lambda=\lambda(t)$ and $\mu=\mu(x,t)$ and each individual is sampled with probability $\rho$ is,

$$q(t) = \frac{\rho\lambda (\lambda-\mu)e^{-(\lambda-\mu)t}}{\rho\lambda+(\lambda(1-\rho)-\mu)e^{-(\lambda-\mu)t}}$$

the cumulative distribution function is,

$$Q(t) = \frac{\rho\lambda(1-e^{-(\lambda-\mu)t})}{\rho\lambda+(\lambda(1-\rho)-\mu)e^{-(\lambda-\mu)t}}.$$

The Calibrated CPP is a calibrated tree prior using the CPP. Calibrated tree priors are used for molecular clock dating by conditioning on the existence and ages of the most recent common ancestors of monophyletic clades.

## Using CalibratedCPP with BEAST3

### Requirements

- [BEAST3](https://github.com/CompEvol/beast3) (BEAST v2.8.0 or later), which includes BEAUti.
- The [ORC](https://github.com/jordandouglas/ORC) package (v1.3.1 or later).

### Installation

CalibratedCPP is not yet listed in the BEAUti Package Manager, so it is installed from the release ZIP.

1. Install ORC: open BEAUti, choose `File > Manage Packages`, select **ORC** and click **Install/Upgrade**.
   Or from a terminal:
   ```bash
   packagemanager -add ORC
   ```
2. Download `calibratedcpp-beast-<version>.zip` from the [releases page](https://github.com/BEAST2-Dev/CalibratedCPP/releases).
3. Unzip it into a folder called `CalibratedCPP` inside the BEAST 2.8 package directory:

   | OS      | Package directory                               |
   |---------|-------------------------------------------------|
   | macOS   | `~/Library/Application Support/BEAST/2.8/`      |
   | Linux   | `~/.beast/2.8/`                                 |
   | Windows | `%USERPROFILE%\BEAST\2.8\`                      |

   For example, on macOS:
   ```bash
   mkdir -p ~/Library/Application\ Support/BEAST/2.8/CalibratedCPP
   cd ~/Library/Application\ Support/BEAST/2.8/CalibratedCPP
   cp calibratedcpp-beast-<version>.zip .
   unzip calibratedcpp-beast-<version>.zip
   ```
4. Restart BEAUti.

To check the installation, run `beast -version`. The output should contain
`Loading package calibratedcpp v<version>` and no line saying
`Skipping modules with unsatisfied dependencies in .../CalibratedCPP`.

## For developer

Build the package:
```bash
mvn clean package -DskipTests
```

Run an example XML with BEAST:
```bash
mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-validate src/test/resources/calibratedcpp/examples/b3test/b3_b3.xml"
```
Start BEAUti:
```bash
cd calibratedcpp-beast
mvn exec:exec -Dbeast.module=beast.fx -Dbeast.main=beastfx.app.beauti.Beauti
```

### Release

This repo does not yet have an automated `ci-publish.yml` / `release.sh` (unlike
the [gold-standard BEAST 3 package setup](https://github.com/CompEvol/beast3/blob/master/scripts/package-release-setup.md)),
so releases are done manually:

1. Tag and push the release:

```bash
git tag v0.0.1
git push origin v0.0.1
```

2. Build the BEAST3 package ZIP:

```bash
mvn clean package
```

This produces `calibratedcpp-beast/target/calibratedcpp-beast-<version>.zip`
(built from `calibratedcpp-beast/src/assembly/beast-package.xml`), containing
the package jar, `version.xml`, and examples.

Create a GitHub release for the tag and attach the ZIP.

Add/update the CBAN entry so the package is discoverable in BEAUti: submit
a PR to [CompEvol/CBAN/packages2.8.xml](https://github.com/CompEvol/CBAN/blob/master/packages2.8.xml)
pointing at the ZIP's download URL.

## Project structure
CalibratedCPP contains 5 subprojects:

### calibratedcpp-beast

The implementation has the following structure:
- `CalibratedCoalescentPointProcess` extends `SpeciesTreeDistribution` and takes a list of `calibrations`, `tree`, and the `origin` age OR `conditionOnRoot` as inputs.
- `CalibratedBirthDeathModel` extends `CalibratedCoalescentPointProcess` and implements `calculateLogNodeAgeDensity()` and `calculateLogNodeAgeCDF()` with node age density and CDF for the constant rate birth-death process.
- `CalibratedBirthDeathSkylineModel` extends `CalibratedCoalescentPointProcess` and implements `calculateLogNodeAgeDensity()` and `calculateLogNodeAgeCDF()` with node age density and CDF for the birth-death process with piecewise constant rates.
- `CalibratedAgeDependentExtinctionModel` extends `CalibratedCoalescentPointProcess` and implements `calculateLogNodeAgeDensity()` and `calculateLogNodeAgeCDF()` for the case when individuals have arbitrary lifetime distributions and give birth at a constant rate. The special case where individuals have Erlang distributed (Gamma distributed with integer shape parameter) lifetimes has a fast solution.

### calibratedcpp-lphy

The implementation has the following structure:
- `AbstractCalibratedCPPTree` is the base class of the calibrated generators and takes `n`, `rho`, `calibrations`, `otherNames`, and the `stemAge` OR `rootAge` as inputs. Subclasses implement `logCDF()` with the node age CDF. If there is a root calibration the tree is root conditioned (`stemAge` is ignored). Otherwise `stemAge` is used, or sampled from the process if not given (supercritical rates only).
- `CPPTree` (`CPP`) generates an uncalibrated CPP tree with constant rates, conditioned on `rootAge` or with a random stem age. Without `n` the number of tips is random.
- `CalibratedCPPTree` (`CalibratedCPP`) extends `AbstractCalibratedCPPTree` with the node age CDF for the constant rate birth-death process (`lambda`/`mu` or `diversification`/`turnover`).
- `CalibratedBirthDeathSkylineTree` extends `AbstractCalibratedCPPTree` with the node age CDF for the birth-death process with piecewise constant rates, given as per-epoch arrays with `changeTimes` (ages, present-to-past).
- `CalibratedAgeDependentExtinctionTree` extends `AbstractCalibratedCPPTree` for individuals with an arbitrary `lifetimeModel` (`weibullLifetime`, `gammaLifetime` or `expLifetime`) and a constant birth rate `lambda` or `reproductiveNumber`.
- `CladeArrangement` arranges the maximal calibrated clades among the free lineages, then each clade is simulated recursively.
- `ConditionedMRCAPrior` takes an array of `calibration(taxa, upper, lower)` and samples the calibrated ages jointly, respecting nested and overlapping clades, with coverage `p` (default 0.9).
- `UniformMRCA` and `OffsetExponentialMRCA` sample each calibration age independently, and `toArray` collects them into a `CalibrationArray`.
- `TruncatedLogNormal` is a LogNormal truncated to (0, max].

### calibratedcpp-lphy-studio

The Lphy studio is a visualiser that users can type in Lphy scripts directly or load local lphy scripts.
Calibrations can be viewed as calibration taxa names and the sampled ages.

### calibratedcpp-lphybeast

This subproject converts the calibratedcpp-lphy generators to BEAST3 XML:
- `CPPToBEAST`, `CalibratedCPPToBEAST` and `CalibratedSkylineCPPToBEAST` map `CPP`, `CalibratedCPP` and `CalibratedBirthDeathSkylineTree` to `CalibratedBirthDeathSkylineModel`. Rates become `SkylineParameter`s (with `changeTimes` and `timesAreAges=true` for the skyline tree).
- `CalibratedAgeDependentExtinctionCPPToBEAST` maps `CalibratedAgeDependentExtinctionTree` to `CalibratedAgeDependentExtinctionModel`, with the lifetime model converted to a BEAST `Weibull`, `Gamma` or `Exponential`. If `reproductiveNumber` is used, `birthRate = R0 / mean(lifetime)` is written as a fixed value.
- `conditionOnRoot` is `true` when there is a root calibration (or a `rootAge` without calibrations). Otherwise the simulated stem age is set as the `origin`. `conditionOnCalibrations` defaults to `true` iff calibrations are provided. For `CalibratedCPP` it can be overridden with `-conditionOnCalibrations true|false` on `convert`/`run`.
- Calibrations from `ConditionedMRCAPrior` become one joint `CalibrationPrior` (one `CalibrationCladePrior` per clade, same bounds and coverage), preserving the nested/overlap structure.
- Calibrations from `UniformMRCA` / `OffsetExponentialMRCA` (via `toArray`) become independent per-clade `MRCAPrior`s with `Uniform(lower, upper)` / `OffsetReal(offset, Exponential(mean))`, handled by `UniformMRCAToBEAST` and `OffsetExponentialMRCAToBEAST`.
- Priors on multi-epoch skyline rates are converted as written in the LPhy script. For a Markov chain prior across epochs, use `ExpMarkovChain`, e.g. `lambda ~ ExpMarkovChain(initialMean=1.5, n=3);` as in `calibratedBDSky_multiEpoch.lphy`, which maps to a `MarkovChainDistribution`. Draws with `replicates=n` stay i.i.d.

### calibratedcpp-lphybeast-launcher

This module is for launching lphybeast.
Run from the project root:
```angular2html
mvn -pl calibratedcpp-lphybeast-launcher exec:exec -Dlphybeast.args="convert ../calibratedcpp-lphy/examples/example.lphy"
mvn -pl calibratedcpp-lphybeast-launcher exec:exec -Dlphybeast.args="run -l 30000000 ../calibratedcpp-lphy/examples/example.lphy"
```

One calibratedcpp-only flag is available on `convert`/`run`, in addition to lphybeast's own
options (paths inside `-Dlphybeast.args="..."` should be absolute, since the forked process's
working directory is `calibratedcpp-lphybeast-launcher/`, not the repo root):
```bash
# ConditionedMRCAPrior calibrations always become one joint CalibrationPrior; for independent
# per-clade MRCAPriors, declare the calibrations with UniformMRCA / OffsetExponentialMRCA
mvn -pl calibratedcpp-lphybeast-launcher exec:exec -Dlphybeast.args="convert ../calibratedcpp-lphy/examples/example.lphy"

# -conditionOnCalibrations: specify conditionOnCalibrations (true/false)
mvn -pl calibratedcpp-lphybeast-launcher exec:exec -Dlphybeast.args="convert -conditionOnCalibrations false ../calibratedcpp-lphy/examples/example.lphy"

# it works with 'run' (convert + launch BEAST) the same way
mvn -pl calibratedcpp-lphybeast-launcher exec:exec -Dlphybeast.args="run -conditionOnCalibrations false ../calibratedcpp-lphy/examples/example.lphy"
```

## Well-Calibrated Study
Run LPhyBEAST using the configuration described in the [Developer Guide](#developer-guide).
Simulated parameter values will be written to the `.log` file, while the trees, alignment, and calibrations information will be saved to separate output files.
The simulated data are set as the starting values in the LPhyBEAST-generated XML, which can be passed directly to BEAST3 for Bayesian phylogenetic inference.
BEAST3 produces a posterior distribution that can be compared with the data generated by LPhyBEAST for well-calibrated study.

Run from the project root:
```bash
# Convert with 100 replicates
mvn -pl calibratedcpp-lphybeast-launcher exec:exec -Dlphybeast.args="convert -r 100 ../calibratedcpp-lphy/examples/wellCalibratedStudy.lphy"

# Run BEAST3 on each replicate
for i in {0..99}; do
    echo "Running wellCalibratedStudy_r${i}.xml"
    mvn -pl calibratedcpp-beast exec:exec -Dbeast.args="-overwrite examples/b3test/wellCalibratedStudy_r${i}.xml"
done
```

## License

CalibratedCPP is free software. It may be modified and distributed under the terms
of the GNU General Public License version 3 or, at your option, any later
version. A copy of this license should be found in the file COPYING located in
the root directory of this repository. If this file is absent for some reason,
it can also be retrieved from https://www.gnu.org/licenses.
