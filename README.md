# Stochastic Volatility, Structural Instability, and Density Forecasting in Bayesian Macroeconomic VARs

[![tests](https://github.com/tonykark1/bvar-structural-instability/actions/workflows/tests.yml/badge.svg)](https://github.com/tonykark1/bvar-structural-instability/actions/workflows/tests.yml) [![coverage](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/tonykark1/bvar-structural-instability/badges/coverage.json)](https://github.com/tonykark1/bvar-structural-instability/actions/workflows/tests.yml)

This R project evaluates five density forecasting procedures on 120 monthly FRED-MD vintages from January 2015 through December 2024. It compares constant covariance, latent stochastic volatility, a rolling window, and a window selected by a conservative mean-instability rule. It uses a monthly-vintage pseudo-real-time design with a separate frozen revised evaluation sample.

Start with the [working paper](reports/paper.md), [executive summary](reports/executive-summary.md), and [technical appendix](reports/technical-appendix.md). The rendered HTML is in `reports/paper.html` and embeds the figures. The [pre-analysis plan](reports/preanalysis-plan.md) and its numbered amendments record design choices and the motivation for software and simulation changes. [The GitHub release](https://github.com/tonykark1/bvar-structural-instability/releases/tag/research-2026-11) carries the larger executed forecast checkpoints.

## Model card

| | |
|---|---|
| Purpose | Test whether stochastic volatility or adaptive estimation windows improve one-month density forecasts from Bayesian VARs on US macro data in real time. |
| Intended use | Pre-registered research evidence and a reproducible pseudo-real-time forecasting pipeline. |
| Not for | Policy or trading forecasts. Every hypothesis is labelled inconclusive. |
| Data | 120 FRED-MD vintages (2015-2024), five monthly series, frozen with SHA-256 digests. |
| Key assumptions | Standardized CRPS as the primary loss, a 12-month circular block bootstrap with Holm adjustment, and final-vintage targets. |
| Known weaknesses | Some convergence and independent-seed precision checks failed. The break screen never triggered, so M4 equals M2. One dataset only (findings F1-F3). |
| Headline metrics | SV BVAR (M2) cuts mean standardized CRPS from 0.868 to 0.719 against constant covariance (M1), a 17% gain. The bootstrap interval excludes zero, but Holm p = 0.17. |
| Cross-check | The H1 gap and its block-bootstrap interval were rebuilt with `boot::tsboot`. See [Independent cross-check](#independent-cross-check). |

## Main result

Allowing stochastic volatility mattered far more than adapting the estimation window. Over 120 real-time vintages, the SV BVAR (M2) cut mean standardized one-month CRPS from 0.868 to 0.719, **17% lower than the constant-covariance BVAR (M1)**. Almost all of that gain arrives in and after the 2020 shock. A rolling 180-month window (M3, 0.729) added nothing over M2. The conservative break screen never triggered (0 of 120 origins), so M4 equals M2. The bootstrap interval for M2 − M1 excludes zero, but the Holm-adjusted p-value is 0.17, and some convergence and independent-seed precision checks failed. The paper therefore labels every hypothesis *inconclusive* rather than claiming a win.

| Model | Covariance / window | Std. CRPS (1m) |
|---|---|---:|
| M0 | Independent Bayesian AR(1) | 0.884 |
| M1 | BVAR, constant covariance | 0.868 |
| **M2** | **BVAR + stochastic volatility** | **0.719** |
| M3 | SV, rolling 180 months | 0.729 |
| M4 | SV, break-triggered window | 0.719 |

![Cumulative density loss relative to M1](results/figures/07-cumulative-crps.png)

## Quick start

The break screen behind model M4 runs on simulated data in under a second, once the packages from `Rscript setup.R` are installed. From the repository root:

```r
source("src/bootstrap.R"); source("config/default.R"); source("src/breaks.R")

# Five AR(1) series, 300 months: a coefficient break and a pure volatility shift at month 151
simulate <- function(type, seed) {
  set.seed(seed); y <- matrix(0, 300, 5, dimnames = list(NULL, default_config$variables))
  for (t in 2:300) {
    phi <- if (type == "coefficient" && t > 150) -0.7 else 0.7
    sd  <- if (type == "volatility" && t > 150) 3 else 1
    y[t, ] <- phi * y[t - 1, ] + rnorm(5, sd = sd)
  }
  y
}
cfg <- modifyList(default_config, list(p = 1L, min_regime = 50L, break_alpha = 0.05))
dates <- seq(as.Date("1990-01-01"), by = "month", length.out = 300)
for (type in c("coefficient", "volatility")) {
  b <- detect_break(simulate(type, 44), dates, cfg, seed = 111, reps = 299)
  cat(sprintf("%-11s break accepted: %-5s window starts at month %d\n", type, b$accepted, b$start))
}
```

```text
coefficient break accepted: TRUE  window starts at month 151
volatility  break accepted: FALSE window starts at month 1
```

The screen is built to react to mean-equation breaks and not to volatility shifts. On the real FRED-MD vintages it never triggered, so M4 equals M2.

## Validation findings

Scope: a pre-registered research comparison of density forecasts on one macroeconomic dataset. It is not a production forecasting system. The [technical appendix](reports/technical-appendix.md) has the full diagnostics.

| ID | Area | Finding | Severity | Status | Evidence |
|---|---|---|---|---|---|
| F1 | Inference | The bootstrap interval for M2 against M1 excludes zero, but the Holm-adjusted p-value is 0.17. | Medium | Open, accepted. Every hypothesis is labelled inconclusive. | [reports/paper.md](reports/paper.md) |
| F2 | Posterior quality | Some convergence and independent-seed precision checks failed. | Medium | Open, accepted. Reported in the technical appendix. | [reports/technical-appendix.md](reports/technical-appendix.md) |
| F3 | Design | The conservative break screen never triggered (0 of 120 origins), so the break-window model M4 could not be evaluated separately from M2. | Low | Open, accepted. | `tests/test-breaks.R` |
| F4 | Robustness of code | The break screen catches errors from `strucchange` and returns NA, so without that package it silently rejects every break. | Low | Open. `setup.R` installs the package, and the break test fails if it is missing. | `src/breaks.R` |
| F5 | Data vintage | FRED-MD revises its files. | Low | Mitigated. The data stage checks SHA-256 digests against `data/frozen-sha256.csv`, and the processed bundle is committed. | `run.R` |
| F6 | Inference | The headline H1 comparison was recomputed from the committed per-origin scores, with the bootstrap rerun through `boot::tsboot`. | Info | Verified. The CRPS means and the -0.1486 gap match. The interval (-0.332 to -0.034 against -0.340 to -0.033) and p = 0.056 differ only by resampling noise. | `tools/crosscheck/h1_boot.csv` |

## Independent cross-check

The headline H1 result was rebuilt from the committed per-origin scores (`results/full_13f8af14f25e/scores.csv`), with the circular block bootstrap rerun through R's standard `boot::tsboot` (12-month blocks, 1,999 replications) in place of this repo's own resampler:

```sh
Rscript --vanilla tools/crosscheck/h1_boot.R
```

| Quantity | Paper | `boot::tsboot` | Difference |
|---|---:|---:|---:|
| M1 mean standardized CRPS | 0.868 | 0.8675 | rounding |
| M2 mean standardized CRPS | 0.719 | 0.7190 | 0 |
| M2 - M1 | -0.1486 | -0.1486 | 0 |
| 95% interval | -0.3401 to -0.0329 | -0.3322 to -0.0338 | under 0.008 |
| Bootstrap p-value | 0.056 | 0.0555 | -0.0005 |

The point estimates are identical. The interval and p-value differ only by resampling noise, because the two bootstraps draw different blocks. The check takes the posterior draws as given. Refitting the BVARs with a second sampler is outside its scope.

## Reproduce

Install R 4.6.x and run from the repository root. On Windows, put R's `bin` directory on PATH or invoke Rscript by absolute path.

```sh
Rscript reproduce.R
```

For independently restartable stages:

```sh
Rscript setup.R
Rscript run.R data
Rscript run.R test
Rscript run.R smoke
Rscript run.R pilot
Rscript run.R full
Rscript run.R robustness
Rscript run.R precision
Rscript run.R floor_sensitivity
Rscript run.R report
```

`Rscript tools/coverage.R` measures line coverage of the forecasting modules by `tests/` (needs `covr`).

The data stage downloads exact named source snapshots from the St. Louis Fed. Compare their SHA-256 digests against `data/frozen-sha256.csv`. The repository includes the selected-series snapshot bundle used in computation. To rerun offline after installing dependencies, skip the data stage and keep this bundle in place. The original full source archive and evaluation CSV are preserved locally under `data/raw/`. The release checkpoints go in `results/checkpoints/`. Package versions and platform details are recorded in `results/audit/`. Set `BVAR_WORKERS=1` for a machine that cannot open local worker sockets, or select a smaller worker count for limited hardware. Worker count does not change the simulation seeds or checkpoint identity.

`data/forecast-target-audit.csv` records the last available raw month for each series, the common training cutoff, matched target vintages, and revisions. The archives on the release preserve the repository-relative checkpoint paths. Extract them at the repository root to inspect or reuse the saved draws.

| Model | Mean and covariance |
| --- | --- |
| M0 | Independent Bayesian AR(1) regressions |
| M1 | Expanding shrinkage BVAR with constant covariance |
| M2 | Expanding shrinkage BVAR with Cholesky stochastic volatility |
| M3 | Same family as M2, using only the latest 180 months |
| M4 | Same family as M2, using a post-break window if the training-only screen passes. Otherwise uses the M2 draws. |

Forecast loss, interval coverage, PIT, and joint energy scores are derived directly from predictive simulations. Primary inference compares paired losses with a moving-block bootstrap. The paper records realized target counts, posterior convergence, independent-seed precision and hypothesis decisions. Frequency of numerical retries and model-level convergence flags are available in the run logs. Optional Markov-switching volatility is outside the implemented hierarchy.

## Data and licence

Code is released under the [MIT licence](LICENSE). Data come from [FRED-MD](https://research.stlouisfed.org/econ/mccracken/fred-databases/) (McCracken and Ng, 2016, *Journal of Business & Economic Statistics* 34(4)), published by the Federal Reserve Bank of St. Louis. They remain subject to the provider's terms.
