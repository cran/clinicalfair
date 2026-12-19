# clinicalfair 0.2.0

## Input checks

* `fairness_data()` accepted predictions outside [0, 1] and infinite
  ones. Both are now an error. Every value of `threshold` must lie
  between 0 and 1; 0 and 1 themselves are allowed.
* Factor labels were converted through their level codes, so
  `factor(c(0, 1))` became 1 and 2 and the metrics were computed on
  the wrong labels. Labels are now read by value: a factor or
  character vector holding `"0"` and `"1"` is converted, anything else
  is an error. Results obtained from factor labels with 0.1.0 or 0.1.1
  should be recomputed.
* `fairness_metrics()` stops on an unknown metric name, which used to
  be dropped without notice, and checks `ci`, `n_boot` and `ci_level`.
* `threshold_optimize()` checks `min_accuracy` and `grid_resolution`,
  and `plot_calibration()` checks `n_bins`. A `grid_resolution` above
  0.5 used to fail inside `seq()`.
* `fairness_data()` rejects missing group values held as a factor
  level, as made by `addNA()`, which passed the `NA` check and then
  broke `fairness_metrics()`. It also rejects empty group names (`""`, as
  `read.csv()` gives for blank cells), on which `threshold_optimize()`
  failed.
* `intersectional_fairness()` checks that every attribute has the same
  length as `predictions` and holds no `NA`, and checks
  `min_group_size`. A shorter attribute used to be recycled, and an
  `NA` became a group of its own.
* `fairness_report()` stops unless `metrics` is a `fairness_metrics`
  object with its reference group, the `group`, `metric`, `value` and
  `ratio` columns, and at least one row for another group. A plain
  table, such as one written to a file and read back, and a table cut
  down to the rows of the reference group used to be reported as free
  of violations although nothing had been compared.

## Metrics that cannot be estimated

* `fairness_metrics()` gains the columns `n`, `status` and `reason`.
  `n` counts the records behind the metric in the group: the group
  size for selection rate, accuracy and Brier score, the positives for
  TPR, the negatives for FPR, the predicted positives for PPV, and the
  smaller of the positive and negative counts for AUC. When `n` is
  zero the metric has `value = NA` and `status = "not_estimable"`,
  with the reason alongside. `ratio` stays `NA` when either value is
  missing or the reference value is zero.
* The AUC of a group was `NA` when its numbers of positive and negative
  records multiplied to more than `.Machine$integer.max`, for example
  50,000 of each. The counts are now multiplied as doubles.
* `fairness_report()` gains `$not_assessed`, the comparisons that have
  no ratio and the reason for each. The recommendation no longer reads
  "No fairness violations detected" when some comparisons could not be
  made.
* New columns and list elements are added after the existing ones, so
  code that selects them by position still gets what it got from
  0.1.1.
* `threshold_optimize()` scored the TPR of a group with no positive
  record, and the FPR of a group with no negative record, as zero.
  The rate is now left out of the search for that group, with a
  warning, and listed in `$not_estimable`. Apart from exact ties,
  described next, and the rounding of the grid, described below, the
  thresholds chosen are the same as before.
* When two or more grid values are equally close to the target,
  `threshold_optimize()` now chooses the first (lowest) of them, with
  either objective. 0.1.1 settled such ties by floating-point
  rounding, which sometimes picked a later one, so in these cases the
  thresholds can differ from 0.1.1, and so can the accuracy they give
  and whether it reaches `min_accuracy`.
* `threshold_optimize()` returns `$status`. When neither the optimized
  thresholds nor the thresholds the object carries reach
  `min_accuracy` the status is `"below_min_accuracy"`, the thresholds
  and `$accuracy_after` are `NA` and `$after` is `NULL`; the original
  threshold used to be returned as though it met the floor. Only these
  two candidates are compared, so the status does not mean that no
  threshold could reach it.
* For a group with a single outcome class, `plot_roc()` drew a line
  along TPR = 0 (no positives) or FPR = 0 (no negatives); such a group
  is now left out with a warning, and `plot_roc()` stops when no group
  has both classes. `autoplot()` leaves out values that are not
  estimable and counts them in the caption, and stops with a message
  when no value is estimable.

## Bootstrap intervals

* `fairness_metrics(ci = TRUE)` gains the column `n_boot`, the number
  of replicates in which the metric could be computed. In a small
  group this can be well below the number requested.
* The help page states that the intervals are for the metric within a
  group and do not apply to `ratio` or `difference`, that they are too
  narrow when `n` is small, and that at least 1000 replicates are
  advisable. It no longer recommends them for regulatory or
  publication use.
* When every bootstrap replicate of a metric takes the same value in a
  group, as for a rate of 0 or 1, `fairness_metrics()` gives no
  interval for it: `ci_lower` and `ci_upper` are `NA`, and the new
  column `ci_reason` says that the replicates do not vary in this
  group. Such an interval used to have zero width. The printed result
  says how many rows have limits left out.

## Comparisons with the reference group

* `fairness_metrics(ci = TRUE)` also returns percentile bootstrap
  limits for the ratio and the difference to the reference group, in
  `ratio_lower`, `ratio_upper`, `difference_lower` and
  `difference_upper`, with the numbers of replicate pairs behind them
  in `n_boot_ratio` and `n_boot_difference`. Replicate b of a group is
  paired with replicate b of the reference group. A pair whose
  reference value is zero gives an infinite ratio, unless the group's
  value is zero too, in which case the pair is left out. So
  `ratio_upper` can be `Inf`. The limits are left out, with the reason
  in `ci_reason`, when the replicates of the group or of the reference
  group do not vary, and `n_boot_ratio` and `n_boot_difference` are
  then 0. `ci_reason` and the six columns come after `reason`, and
  `n_boot` comes last. `value` is the same as before, and so are
  `ci_lower` and `ci_upper` for the same state of the random number
  generator, unless the replicates do not vary.
* `fairness_metrics()` gains `seed`. When it is given, the bootstrap
  starts from that seed with R's default generators and the caller's
  random number state is put back afterward, also when the call
  fails. Without it the caller's generator is used and advanced, as
  before.
* `fairness_metrics()` gains `adjust`. With `adjust = "bonferroni"`
  the limits for ratio and difference are computed at the level
  `1 - (1 - ci_level) / m`, where `m` is the number of comparisons
  with the reference group that get limits: those with a ratio or a
  difference, such as net benefit against a reference value at or
  below zero, which has a difference only. `m` is counted before the
  limits of comparisons whose replicates do not vary are left out.
  With no such comparison `m` is 0 and the limits keep `ci_level`. The
  intervals for each group's own value keep `ci_level`. `m` and the
  level are stored as attributes and shown when the result is printed.
  A message says so when `n_boot` leaves fewer than 25 replicates
  beyond each limit, unless `m` is 0.
* `fairness_report()` gains `ci`, `n_boot`, `ci_level`, `adjust` and
  `seed`. `$flags` holds the comparisons whose ratio is outside
  [0.8, 1.25], as in 0.1.1, also when the metrics carry intervals,
  whether computed by the report or passed to it. With intervals every
  comparison that has a ratio is also classified in the new element
  `$comparisons`: `"outside"` when the whole interval of the ratio is
  outside [0.8, 1.25], `"within"` when the whole interval is inside,
  and `"inconclusive"` when it crosses a band limit. A ratio without
  limits, as when the bootstrap replicates of one of the two groups do
  not vary, is not classified, and the column `reason` says why. The
  recommendation adds how many intervals fall in each class. The
  help page says that the intervals do not allow for the default
  reference group, the group with the highest selection rate in the
  data, and advises naming `reference_group` in `fairness_data()`.
  Without intervals the report is not affected by these additions. It
  differs from 0.1.1 in the checks of `metrics`, in `$not_assessed`,
  in its wording, in the treatment of ratios at a band limit and in
  the printing of ratios close to a band limit, as other points
  describe.
* When nothing is flagged, the recommendation of `fairness_report()`
  reads "No ratio outside [0.8, 1.25]: every ratio is within the
  band." and no longer "No fairness violations detected under the
  four-fifths rule." A ratio screen cannot show that a model is fair.
  Code that matches the old text has to match the new one.
* In `fairness_report()` a ratio, or a limit of its interval, within a
  relative tolerance of `sqrt(.Machine$double.eps)` of 0.8 or 1.25
  counts as at that band limit, and so as inside the band. A ratio that
  equals a band limit can be computed as slightly outside it: that of
  4/7 to 5/7 comes out as 0.7999999999999999, and was flagged.
* `intersectional_fairness()` gains `reference_group`, and `metrics`,
  `ci`, `n_boot`, `ci_level`, `adjust` and `seed`, which are passed to
  `fairness_metrics()`, so that NPV, FNR, specificity and net benefit
  can be computed for the crossed groups too. The default reference
  is unchanged: the group with the highest selection rate is the
  reference whatever its size, and the help page now says that a small
  group can end up as the reference.

## Further metrics

* `fairness_metrics()` computes four more metrics on request:
  `"npv"`, `"fnr"`, `"specificity"` and `"net_benefit"`, the net
  benefit at the decision threshold (Vickers and Elkin 2006). The
  default set of seven is unchanged; the help page no longer says that
  the default computes all available metrics. Net benefit is not
  estimable at a threshold of 1, and its `ratio` is `NA` unless the
  reference value is positive.
* The threshold metrics, the AUC and the Brier score are tested
  against yardstick, with tied scores, three groups and a factor
  outcome in either level order. `yardstick (>= 1.4.0)` is added to
  `Suggests` for these tests, which are skipped without it.
* Further tests compute the reported numbers a second time: the
  ratio and difference of every metric from yardstick's values; net
  benefit from the formula of Vickers and Elkin (2006), also with a
  threshold for each group; the bootstrap limits of all eleven
  metrics, and of their ratios and differences, from a replay of the
  resampling with yardstick inside each replicate; the calibration
  intercept and slope and their Wald limits from `stats::glm()` and
  `confint.default()`; the O/E limits and the calibration comparisons
  from their formulas; the bin shares and Wilson limits of
  `plot_calibration()` from `stats::prop.test(correct = FALSE)`; and
  the values `threshold_optimize()` and `intersectional_fairness()`
  report from yardstick. No number that 0.1.1 reported changed as a
  result. The package has not been compared with pROC,
  CalibrationCurves, dcurves, rms, fairmetrics or jfa.

## Calibration

* New function `calibration_metrics()`: for each group the ratio of
  observed to expected events (O/E), the calibration intercept and the
  calibration slope, with confidence intervals, and the comparison
  with the reference group (ratio of O/E ratios, difference of
  intercepts and of slopes) with intervals. A value that cannot be
  estimated is `NA` with a reason: all three in a group without
  events or without non-events, and intercept and slope in a group
  with predictions of exactly 0 or 1. The intercept is the
  calibration intercept with the slope fixed at 1, also called
  calibration-in-the-large, as the help page states.
* In a group with fewer than 10 events or fewer than 10 non-events,
  `calibration_metrics()` gives the intercept and the slope without
  their Wald intervals, which are unreliable there: `ci_lower` and
  `ci_upper` are `NA`, and the column `ci_reason` says which count is
  below 10. The limits of the differences to the reference group are
  left out in the same way when either group has too few; `ci_reason`
  then says whether the count is below 10 in this group, in the
  reference group or in either group. The printed result says how
  many rows have limits left out. O/E keeps its interval.
* The standard errors of the calibration intercept and slope are
  computed from the information at the fitted probabilities, by the
  formulas of the help page. The limits agree to eight digits with
  `confint.default()` of a `stats::glm()` fit iterated until it no
  longer changes. `vcov()` of a fit takes its weights from the last
  iteration, one step before the final estimate, which moves the
  limits in about the fifth or sixth digit.

## Plots and reports

* `plot_roc()` joins the points of each curve in order of decreasing
  threshold, from (0, 0) to (1, 1), with a diagonal step where records
  of both classes share a score. It used to join them in order of FPR,
  so the curve dropped at every vertical step, and a group with scores
  of exactly 1 did not start at (0, 0).
* The recommendation of `fairness_report()` no longer says that
  metrics "violate the four-fifths rule". For selection rate it says
  how many ratios to the reference group are below 0.8 or above 1.25,
  and for the other metrics how many ratios are outside the
  [0.8, 1.25] band. The help pages say that the band applies the
  four-fifths rule only when the reference group has the highest
  selection rate, as it has by default; against a named reference
  group, a group below four-fifths of the highest rate may not be
  flagged.
* The recommendation of `fairness_report()` no longer ends with
  "Consider threshold adjustment or model recalibration." whatever
  was flagged. It adds one sentence for each kind of metric flagged:
  rates at the decision threshold point to `threshold_optimize()` and
  `calibration_metrics()`, predictive values and accuracy to how
  common the outcome is in each group, and AUC, the Brier score and
  net benefit to what each depends on. The help pages of
  `fairness_metrics()` and `fairness_report()` give the source of the
  band for selection rates, the four-fifths rule of the Uniform
  Guidelines on Employee Selection Procedures (1978), 29 CFR
  1607.4(D), call it a screening convention for the other metrics,
  and no longer give "difference < 0.05" as a common threshold. The
  references of `fairness_metrics()` list the Uniform Guidelines in
  place of Obermeyer et al. (2019), which the page did not cite.
* When the report of `fairness_report()` is printed, a ratio or
  interval limit that rounds to 0.8 or 1.25 at three decimals without
  being at that band limit is shown with enough significant digits to
  tell it from the limit. A flagged ratio of 0.7998 used to be printed
  as 0.8.
* `plot_roc()` builds each curve from one ordering of the predicted
  values and the cumulative counts of positive and negative records,
  instead of counting every record again at every cut. The points
  drawn are the same. On one machine, a group of 20,000 records with
  distinct scores took about 21 seconds and now takes well under one.
* `plot_calibration()` gains `binning`. With `binning = "quantile"`
  each group is cut at its own quantiles of the predicted probability,
  of type 7, so the bins hold about the same number of records instead
  of covering equal parts of the scale. Records with the same predicted
  probability share a bin, so a group can have fewer bins than
  `n_bins`, and a group whose predictions are all equal has one. The
  default stays `"equal_width"`, and its output is unchanged.
* `plot_calibration()` gains `ci` and `ci_level`. With `ci = TRUE` the
  observed share in each bin carries a Wilson score interval, and the
  plot's data gains the columns `rate_lower` and `rate_upper`.
* `autoplot()` for a `fairness_metrics` object no longer lists `"roc"`
  and `"calibration"` among the values of `type`. Both only stopped
  with an error, because the object holds the metric values and not
  the records a curve is drawn from. `"disparity"` is the default and
  the only type; the other two still stop, with an error that names
  `plot_roc()` or `plot_calibration()`. A value that is none of the
  three now gets an error that names `"disparity"` and shows what was
  given. As before, `type = NULL` gives the disparity plot and a value
  may be shortened to its first letters.
* `plot_calibration()` still leaves out bins with fewer than two
  records, and now says so in a message that names each group that
  loses records in this way and how many of its records are left out.
  With quantile bins this happens once `n_bins` is above about half
  the size of a group.

## Thresholds by group

* `fairness_data()` takes a named numeric vector for `threshold`, one
  value per group, and classifies each record at the threshold of its
  own group. A single number behaves as before, and is stored as
  before, with any name it carries, such as the one `quantile()`
  gives. Only a single number named after a group is now an error,
  because the other groups would have no threshold. `$threshold` holds
  the named vector, sorted into the order of `$groups`, when one was
  given. Each group needs a value, every value must lie between 0 and
  1, and values named for groups that are not in the data are dropped
  with a message naming them. A threshold that is not numeric gets the
  error that it must be a number or a named numeric vector.
* `fairness_metrics()` computes net benefit at the threshold of the
  group, and reports it as not estimable in a group whose threshold
  is 1. `threshold_optimize()` computes its targets at, and reverts
  to, the thresholds the object carries, rather than one number for
  every group.
* The warnings and the printed result of `threshold_optimize()` speak
  of "the thresholds the object carries", as the help page and the
  introduction vignette do, where they said "the original
  threshold(s)". 0.1.1 warned "Reverting to original thresholds.".
  Code that matches the old text has to match the new one.
* The thresholds `threshold_optimize()` returns can therefore be
  judged on records the search did not see: pass `$thresholds` to
  `fairness_data()` as its `threshold` argument. The help page of
  `fairness_data()` says that a threshold which differs by group means
  treating people differently by that attribute, and that thresholds
  judged on the records they were chosen from look better than they
  are.
* `threshold_optimize()` rounds its grid of candidates to ten decimal
  places. `seq()` alone returns values that are not the decimals they
  print as: at the default step, 25 of the 99 candidates differed from
  their two-decimal value, so a threshold printed as 0.70 was in fact
  0.70000000000000007, a carried threshold of 0.7 was never a
  candidate, and a returned threshold typed back in could select other
  records than the value it was printed as. A record whose predicted
  risk is exactly a candidate now falls on the selected side of it, so
  the threshold chosen for a group can change. No record of the help
  example or of the vignettes changes class.

## Documentation

* AUC counts tied scores as one half and does not depend on row order;
  this is now documented and tested.
* `threshold_optimize()`: `$after` and `$accuracy_after` are computed
  on the records used to choose the thresholds.
* `threshold_optimize()` is documented as the grid search it is. The
  help page gives the candidates,
  `seq(grid_resolution, 1 - grid_resolution, by = grid_resolution)`
  rounded to ten decimal places, states the cost each objective
  minimizes, and says that no threshold outside the grid is tried:
  with a step of ten decimal places or fewer, a threshold the object
  carries is a candidate only when `grid_resolution` divides it. That
  documentation work did not change the algorithm; the rounding
  described above is the one change to the candidates.
* `fairness_data()` documents how the default reference group is
  chosen: the group with the highest selection rate at the threshold
  of each group, the first in sorted order when several share that
  rate, whatever its size and outcomes. The help page says that the
  choice changes with the data and the threshold, that it need not be
  the group a study would call privileged (in `compas_sim` it is
  `"Black"`, the group flagged most often), and that a ratio below 0.8
  means a lower value of the metric in the compared group whether the
  outcome is a benefit or a harm, so `reference_group` should be set
  by the user.
  The default itself is unchanged, and the argument is no longer
  described as the "privileged" group.
* The help pages carry `\concept` entries for what the functions
  compute, such as subgroup performance, calibration slope, net
  benefit and bootstrap confidence intervals, so that
  `help.search()` finds them by those terms.
* `plot_roc()` documents that the curve has one point per distinct
  predicted value, that tied scores give a diagonal segment, and that
  the trapezoid area under the points is the AUC `fairness_metrics()`
  reports.
* `plot_calibration()` documents which binning is used and that the
  curve of a small group rests on few records per bin.
* The help page of `compas_sim` describes how the data were
  simulated, by the script `data-raw/prepare_compas.R` of the source
  repository, and no longer gives Obermeyer et al. (2019) as their
  source. No record is real, and the outcome is described as
  simulated.
* The help page of `threshold_optimize()` says that it searches a grid
  of group-specific thresholds and is not the equalized-odds
  post-processing of Hardt, Price and Srebro (2016), which is cited
  for the definition of equalized odds.
* The package description, the package help page, the README and the
  introduction vignette describe what the package computes. They no
  longer speak of mitigation strategies or refer to
  regulatory expectations or to the FDA action plan on artificial
  intelligence and machine learning, and they no longer present the
  work of Obermeyer et al. (2019) or of Hardt, Price and Srebro (2016)
  as the methods implemented. The README figures are redrawn with the
  current code and their captions describe what they show; the
  figure drawn from the ProPublica data, which the package does not
  include, is removed. The script that draws the figures,
  `inst/scripts/gen_figures.R`, is left out of the built package; it
  is in the GitHub repository.
* New vignette "A worked example: low birth weight", an audit of a
  logistic model for `MASS::birthwt` with cross-validated predictions,
  which goes through the metrics, the report, the calibration metrics,
  the plots and group-specific thresholds. The thresholds are chosen
  on one half of the cohort and judged on the other, which neither the
  search nor the model behind the risks has seen. `MASS` is added to
  `Suggests` for it.

# clinicalfair 0.1.1

* Not released on CRAN; its changes reach CRAN with 0.2.0. The code
  is that of 0.1.0. The changes are to the package metadata, namely
  the author's ORCID identifier, the URL of the package website and
  the citation, which gives the CRAN DOI, and to the README.

# clinicalfair 0.1.0

* First release on CRAN.
* `fairness_data()`: Bundle predictions, labels, protected attributes.
* `fairness_metrics()`: Group-wise fairness metrics (selection rate,
  TPR, FPR, PPV, accuracy, AUC, Brier) with optional bootstrap CIs.
* `fairness_report()`: Audit report with four-fifths rule screening.
* `threshold_optimize()`: Group-specific threshold mitigation
  (equalized odds / demographic parity) with configurable grid
  resolution.
* `intersectional_fairness()`: Cross-tabulated multi-attribute
  analysis with small-group filtering.
* `autoplot()`, `plot_roc()`, `plot_calibration()`: Visualization.
* Built-in simulated COMPAS dataset for demonstrations.
