<div align="center">

# clinicalfair

*Algorithmic Fairness Assessment for Clinical Prediction Models*

[![CRAN status](https://www.r-pkg.org/badges/version/clinicalfair)](https://CRAN.R-project.org/package=clinicalfair)
[![CRAN checks](https://badges.cranchecks.info/worst/clinicalfair.svg)](https://cran.r-project.org/web/checks/check_results_clinicalfair.html)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/clinicalfair)](https://CRAN.R-project.org/package=clinicalfair)
[![R-CMD-check](https://github.com/CuiweiG/clinicalfair/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/CuiweiG/clinicalfair/actions/workflows/R-CMD-check.yml)
[![DOI](https://img.shields.io/badge/DOI-10.32614%2FCRAN.package.clinicalfair-blue.svg)](https://doi.org/10.32614/CRAN.package.clinicalfair)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

</div>

---

## Overview

`clinicalfair` is a post-hoc fairness auditing toolkit for clinical
prediction models. It evaluates existing models by computing
group-wise fairness metrics, visualizing disparities, and performing
threshold-based mitigation. It needs the predicted probabilities, the
observed outcomes and the group labels, not the model itself.

- **Metrics**: demographic parity, equalized odds, predictive
  parity, AUC, Brier score -- with optional bootstrap confidence
  intervals
- **Calibration**: observed-to-expected ratio, calibration intercept
  and calibration slope by group, with intervals and comparisons with
  the reference group (`calibration_metrics()`)
- **Visualization**: disparity plots, ROC by group, calibration
  curves by group with equal-width or quantile bins and optional
  Wilson intervals
- **Thresholds**: one threshold for all groups, or a named threshold
  for each group
- **Mitigation**: group-specific threshold optimization with
  configurable grid resolution (default 0.01); the thresholds it
  returns can be passed to `fairness_data()` and judged on records
  the search did not see
- **Intersectional**: cross-tabulated analysis (race x sex x age)
  with automatic small-group filtering
- **Reporting**: flags ratios to the reference group outside
  [0.8, 1.25]; for selection rate this applies the four-fifths rule
  only when the reference group has the highest rate, as it does by
  default

---

<div align="center">
<img src="man/figures/fig1_fairness_audit.png" width="700" alt="Selection rate, TPR and FPR by group before and after the threshold search, and ROC curves by group"/>
</div>

> **Figure 1 | Threshold search on the simulated data set
> `compas_sim`.** (**a**) Selection rate, TPR and FPR by
> group at the common threshold of 0.5 (before) and at the
> group thresholds that `threshold_optimize()` chose for the
> equalized-odds objective, 0.58 for the group Black and 0.42
> for the group White (after). The TPR moves from 0.90 and
> 0.57 to 0.78 and 0.80, the FPR from 0.28 and 0.07 to 0.17
> and 0.18, and the overall accuracy from 0.794 to 0.808. The
> two columns have their own horizontal scales. The values
> after the search are in-sample: the thresholds were chosen
> and evaluated on the same records. (**b**) ROC curves by
> group; the AUC is 0.90 in the group Black and 0.89 in the
> group White. The figure is drawn by
> `inst/scripts/gen_figures.R` in the GitHub repository; the
> script is not part of the installed package.

---

## Why clinicalfair?

Existing R packages approach fairness from different angles:

| Package | Focus | clinicalfair difference |
|---------|-------|------------------------|
| `fairmodels` | Model-level fairness (builds on DALEX explainers) | clinicalfair needs no explainer object: it takes vectors of predicted probabilities, outcomes and group labels |
| `fairness` | Metric computation | clinicalfair adds threshold mitigation + intersectional analysis |
| `fairmetrics` | CIs for the difference and ratio of fairness metrics between two groups | clinicalfair gives bootstrap CIs for each group's value and for its ratio and difference to a reference group, with two or more groups, plus audit reports that flag ratios outside [0.8, 1.25] |

`clinicalfair` is meant for auditing a model that has already been
trained, such as one that a clinician or a regulator receives.
`fairness_report()` computes the metrics for each patient subgroup
and flags the ratios to the reference group that lie outside
[0.8, 1.25]:

```r
# One-line audit
fairness_report(fairness_data(predictions, labels, race))
```

---

## Installation

```r
# Released version from CRAN
install.packages("clinicalfair")

# Development version from GitHub
# devtools::install_github("CuiweiG/clinicalfair")
```

## Quick start

```r
library(clinicalfair)
data(compas_sim)

# Create fairness evaluation object
fd <- fairness_data(
    predictions = compas_sim$risk_score,
    labels = compas_sim$recidivism,
    protected_attr = compas_sim$race
)

# Compute metrics
fairness_metrics(fd)

# With bootstrap confidence intervals
fairness_metrics(fd, ci = TRUE, n_boot = 2000)

# Generate audit report
fairness_report(fd)

# Mitigate via threshold optimization
threshold_optimize(fd, objective = "equalized_odds")
```

Predictions must lie between 0 and 1 and labels must be coded 0/1.
A metric with nothing in its denominator, such as the TPR of a group
with no positive record, is returned as `NA` with a `status` and a
`reason`, never as zero, and the report lists the comparison as not
assessed.

The vignette "A worked example: low birth weight" audits a logistic
model for low birth weight in `MASS::birthwt`: bootstrap intervals
for the metrics and the comparisons, calibration by group, and
thresholds chosen on one half of the cohort and judged on the other.
Open it with `vignette("low-birth-weight", package = "clinicalfair")`.

---

<div align="center">
<img src="man/figures/fig2_calibration.png" width="480" alt="Calibration curves by group"/>
</div>

> **Figure 2 | Calibration curves by group in `compas_sim`.**
> Each point is one of ten equal-width bins of predicted
> probability, placed at the mean prediction of its records
> and the share of them with the outcome; the point size
> grows with the number of records in the bin, and bins with
> fewer than two records are left out. Deviation from the dashed
> diagonal indicates miscalibration. At the same predicted
> probability the outcome is less frequent in the group
> Black, whose scores the simulation shifts upward (see
> `?compas_sim`). The figure is drawn by the same script as
> Figure 1.

---

## Functions

| Function | Description |
|----------|-------------|
| `fairness_data()` | Bundle predictions, labels, protected attributes; one threshold for all groups or a named threshold for each group |
| `fairness_metrics()` | Compute group-wise fairness metrics; optional bootstrap CIs for each group and for its ratio and difference to the reference group (`seed`, Bonferroni adjustment); NPV, FNR, specificity and net benefit on request |
| `fairness_report()` | Generate audit report flagging ratios outside [0.8, 1.25]; with bootstrap CIs each ratio is classified as outside the band, within it or inconclusive |
| `threshold_optimize()` | Group-specific threshold mitigation (configurable grid resolution) |
| `intersectional_fairness()` | Cross-tabulated multi-attribute analysis (small-group filtering, choice of metrics and reference group, bootstrap CIs) |
| `calibration_metrics()` | O/E ratio, calibration intercept and calibration slope by group, with CIs and comparison with the reference group |
| `autoplot()` | Disparity bar plots (S3 method) |
| `plot_roc()` | ROC curves by protected group |
| `plot_calibration()` | Calibration curves by group; equal-width or quantile bins (`binning`), optional Wilson intervals (`ci`, `ci_level`) |

---

## Key references

- Hardt M, Price E, Srebro N (2016). Equality of Opportunity in
  Supervised Learning. *NeurIPS*. doi:10.48550/arXiv.1610.02413

## License

MIT
