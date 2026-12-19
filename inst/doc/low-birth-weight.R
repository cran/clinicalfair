## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6,
                      fig.height = 4.5)
has_mass <- requireNamespace("MASS", quietly = TRUE)
knitr::opts_chunk$set(eval = has_mass)

## ----setup--------------------------------------------------------------------
library(clinicalfair)
set.seed(2026)

bw <- MASS::birthwt
bw$race <- factor(bw$race, levels = 1:3,
                  labels = c("White", "Black", "Other"))
table(bw$race)
round(tapply(bw$low, bw$race, mean), 3)

## ----cross-validation---------------------------------------------------------
form <- low ~ age + lwt + smoke + ht + ui
folds <- sample(rep_len(1:10, nrow(bw)))

risk <- numeric(nrow(bw))
for (f in 1:10) {
  fit <- glm(form, family = binomial, data = bw[folds != f, ])
  risk[folds == f] <- predict(fit, newdata = bw[folds == f, ],
                              type = "response")
}
round(range(risk), 3)

## ----threshold-choice---------------------------------------------------------
c(at_0.5 = sum(risk >= 0.5), at_0.3 = sum(risk >= 0.3))
tapply(risk >= 0.5, bw$race, sum)

## ----fairness-data------------------------------------------------------------
fd <- fairness_data(predictions = risk, labels = bw$low,
                    protected_attr = bw$race, threshold = 0.3)
fd

## ----metrics------------------------------------------------------------------
fm <- fairness_metrics(fd, ci = TRUE, n_boot = 2000, seed = 2026)
print(as.data.frame(fm)[, c("group", "metric", "value", "ci_lower",
                            "ci_upper", "n")], digits = 3)

## ----comparisons--------------------------------------------------------------
print(as.data.frame(fm)[fm$group != "White",
                        c("group", "metric", "ratio", "ratio_lower",
                          "ratio_upper", "difference_lower",
                          "difference_upper")], digits = 3)

## ----report-------------------------------------------------------------------
fairness_report(fd, ci = TRUE, n_boot = 2000, seed = 2026)

## ----calibration-metrics------------------------------------------------------
cal <- calibration_metrics(fd)
oe <- cal$metric == "oe_ratio"
print(as.data.frame(cal)[oe, c("group", "value", "ci_lower", "ci_upper",
                               "events", "expected", "ratio",
                               "ratio_lower", "ratio_upper")], digits = 3)

## ----calibration-fit----------------------------------------------------------
print(as.data.frame(cal)[!oe, c("group", "metric", "value", "ci_lower",
                                "ci_upper", "difference",
                                "difference_lower", "difference_upper")],
      digits = 3)

## ----plot-disparity, fig.height = 5-------------------------------------------
autoplot(fm)

## ----plot-roc-----------------------------------------------------------------
plot_roc(fd)

## ----plot-calibration---------------------------------------------------------
plot_calibration(fd, n_bins = 4, binning = "quantile", ci = TRUE)

## ----search-------------------------------------------------------------------
dev <- folds <= 5
bw_dev <- bw[dev, ]
risk_dev <- numeric(nrow(bw_dev))
for (f in 1:5) {
  in_f <- folds[dev] == f
  fit <- glm(form, family = binomial, data = bw_dev[!in_f, ])
  risk_dev[in_f] <- predict(fit, newdata = bw_dev[in_f, ],
                            type = "response")
}
mit <- threshold_optimize(
  fairness_data(risk_dev, bw_dev$low, bw_dev$race, threshold = 0.3)
)
mit$thresholds

## ----held-out-----------------------------------------------------------------
fit_dev <- glm(form, family = binomial, data = bw_dev)
risk_held <- predict(fit_dev, newdata = bw[!dev, ], type = "response")

at_one <- fairness_data(risk_held, bw$low[!dev], bw$race[!dev],
                        threshold = 0.3)
by_group <- fairness_data(risk_held, bw$low[!dev], bw$race[!dev],
                          threshold = mit$thresholds)

rates <- function(x) {
  m <- fairness_metrics(x, metrics = c("selection_rate", "tpr", "fpr"))
  as.data.frame(m)[, c("group", "metric", "value", "ratio")]
}
print(rates(at_one), digits = 3)
print(rates(by_group), digits = 3)

## ----assertions, include = FALSE----------------------------------------------
# every figure quoted in the prose above, checked against the objects
# the chunks built; `tol` is half a unit of the last digit quoted
near <- function(x, y, tol = 5e-4) isTRUE(abs(unname(x) - y) < tol)
sizes <- as.integer(table(bw$race))
rate <- round(tapply(bw$low, bw$race, mean), 3)
stopifnot(
  nrow(bw) == 189L,
  identical(sizes, c(96L, 26L, 67L)),
  near(rate[["White"]], 0.240), near(rate[["Black"]], 0.423),
  near(rate[["Other"]], 0.373),
  near(mean(bw$low), 0.312, 5e-4),
  sum(risk >= 0.5) == 22L,
  sum(risk[bw$race == "Black"] >= 0.5) == 0L,
  fd$reference_group == "White",
  near(min(risk), 0.041), near(max(risk), 0.883),
  # at 0.3 every group has positive and negative predictions
  all(tapply(fd$predicted_class, fd$protected,
             function(x) any(x == 1L) && any(x == 0L)))
)

tpr_black <- fm[fm$group == "Black" & fm$metric == "tpr", ]
tpr_others <- fm$value[fm$metric == "tpr" & fm$group != "Black"]
stopifnot(
  fm$n[fm$group == "Black" & fm$metric == "tpr"] == 11L,
  fm$n[fm$group == "Black" & fm$metric == "fpr"] == 15L,
  fm$n[fm$group == "Black" & fm$metric == "ppv"] == 12L,
  near(tpr_black$ci_lower, 0.33, 5e-3),
  near(tpr_black$ci_upper, 0.91, 5e-3),
  length(tpr_others) == 2L,
  all(tpr_others > tpr_black$ci_lower & tpr_others < tpr_black$ci_upper),
  near(fm$ratio[fm$group == "Black" & fm$metric == "ppv"], 1.68, 5e-3),
  near(fm$ratio[fm$group == "Other" & fm$metric == "tpr"], 0.75, 5e-3)
)

at_half <- fairness_metrics(
  fairness_data(risk, bw$low, bw$race, threshold = 0.5)
)
black_half <- at_half[at_half$group == "Black", ]
stopifnot(
  is.na(black_half$value[black_half$metric == "ppv"]),
  black_half$status[black_half$metric == "ppv"] == "not_estimable",
  black_half$value[black_half$metric == "selection_rate"] == 0,
  black_half$ratio[black_half$metric == "selection_rate"] == 0
)

rpt <- fairness_report(fd, ci = TRUE, n_boot = 2000, seed = 2026)
rpt_plain <- fairness_report(fd)
stopifnot(
  nrow(rpt$comparisons) == 14L,
  all(rpt$comparisons$classification == "inconclusive"),
  identical(paste(rpt$flags$group, rpt$flags$metric),
            c("Black ppv", "Black brier", "Other tpr", "Other fpr",
              "Other ppv")),
  identical(rpt_plain$flags$group, rpt$flags$group),
  identical(rpt_plain$flags$metric, rpt$flags$metric),
  all(rpt$flags$ratio < 0.8 | rpt$flags$ratio > 1.25)
)

oe_row <- function(g) as.data.frame(cal)[cal$group == g & oe, ]
stopifnot(
  near(oe_row("White")$expected, 30.7, 5e-2),
  oe_row("White")$events == 23L,
  near(oe_row("White")$value, 0.75, 5e-3),
  near(oe_row("Black")$expected, 7.19, 5e-3),
  oe_row("Black")$events == 11L,
  near(oe_row("Black")$value, 1.53, 5e-3),
  # each group's own interval holds 1, the ratio of the two does not
  oe_row("White")$ci_lower < 1, oe_row("White")$ci_upper > 1,
  oe_row("Black")$ci_lower < 1, oe_row("Black")$ci_upper > 1,
  near(oe_row("Black")$ratio, 2.04, 5e-3),
  near(oe_row("Black")$ratio_lower, 1.15, 5e-3),
  near(oe_row("Black")$ratio_upper, 3.62, 5e-3),
  oe_row("Black")$ratio_lower > 1
)

intercept <- function(g) cal$value[cal$group == g &
                                     cal$metric == "calibration_intercept"]
diff_black <- cal[cal$group == "Black" &
                    cal$metric == "calibration_intercept", ]
slope_diff <- cal[cal$metric == "calibration_slope" & cal$group != "White", ]
stopifnot(
  near(intercept("Black"), 0.71, 5e-3),
  near(intercept("White"), -0.47, 5e-3),
  near(diff_black$difference, 1.17, 5e-3),
  near(diff_black$difference_lower, 0.22, 5e-3),
  near(diff_black$difference_upper, 2.13, 5e-3),
  # 11 events in the Black group, just enough for its intervals
  sum(bw$low[bw$race == "Black"]) == 11L,
  all(is.na(cal$ci_reason)),
  all(cal$value[cal$metric == "calibration_slope"] < 1),
  # no difference of slopes is resolved
  nrow(slope_diff) == 2L,
  all(slope_diff$difference_lower < 0 & slope_diff$difference_upper > 0)
)

# the Other group: the interval of its intercept difference just excludes
# zero, that of its ratio of O/E ratios just includes 1
diff_other <- cal[cal$group == "Other" &
                    cal$metric == "calibration_intercept", ]
stopifnot(
  near(diff_other$difference, 0.77, 5e-3),
  near(diff_other$difference_lower, 0.04, 5e-3),
  near(diff_other$difference_upper, 1.49, 5e-3),
  diff_other$difference_lower > 0,
  near(oe_row("Other")$ratio, 1.59, 5e-3),
  near(oe_row("Other")$ratio_lower, 0.99, 5e-3),
  near(oe_row("Other")$ratio_upper, 2.55, 5e-3),
  oe_row("Other")$ratio_lower < 1
)

auc <- fm[fm$metric == "auc", ]
roc <- plot_roc(fd)$data
# the highest TPR a group's curve reaches at an FPR of x or less
tpr_at <- function(g, x) max(roc$tpr[roc$group == g & roc$fpr <= x])
bins <- plot_calibration(fd, n_bins = 4, binning = "quantile",
                         ci = TRUE)$data
span <- bins$rate_upper - bins$rate_lower
wide_bins <- plot_calibration(fd, n_bins = 4)$data
stopifnot(
  tpr_at("Black", 0.1) > tpr_at("White", 0.1),
  tpr_at("Black", 0.6) < tpr_at("White", 0.6),
  all(auc$value > 0.67 & auc$value < 0.70),
  max(auc$ci_lower) < min(auc$ci_upper),
  all(bins$n[bins$group == "Black"] %in% 6:7),
  all(bins$n[bins$group == "White"] == 24L),
  sum(wide_bins$group == "Black") == 2L,
  all(wide_bins$bin_mid[wide_bins$group == "Black"] < 0.5),
  min(span[bins$group == "Black"]) > 0.48,
  sum(span[bins$group == "Black"] > 0.5) == 3L,
  max(span[bins$group == "White"]) < 0.365,
  near(max(span[bins$group == "White"]), 0.36, 5e-3)
)

# neither the model behind the held-out risks nor the search saw a
# held-out record: the development risks come from folds 1 to 5 alone
stopifnot(
  sum(!dev) == 94L,
  sum(dev) == 95L,
  identical(sort(unique(folds[dev])), 1:5),
  length(risk_dev) == 95L,
  length(risk_held) == 94L,
  near(unname(mit$thresholds[["Black"]]), 0.38),
  near(unname(mit$thresholds[["Other"]]), 0.25),
  near(unname(mit$thresholds[["White"]]), 0.30)
)

one <- rates(at_one)
grouped <- rates(by_group)
pick <- function(x, g, m, col) x[[col]][x$group == g & x$metric == m]
sel_one <- one$value[one$metric == "selection_rate"]
sel_grouped <- grouped$value[grouped$metric == "selection_rate"]
stopifnot(
  at_one$reference_group == "Black",
  by_group$reference_group == "Other",
  near(pick(one, "Black", "selection_rate", "value"), 0.545),
  near(pick(one, "Other", "selection_rate", "value"), 0.265),
  pick(one, "Black", "selection_rate", "value") == max(sel_one),
  pick(one, "Other", "selection_rate", "value") == min(sel_one),
  near(pick(grouped, "Other", "selection_rate", "value"), 0.618),
  near(pick(grouped, "Black", "selection_rate", "value"), 0.364),
  pick(grouped, "Other", "selection_rate", "value") == max(sel_grouped),
  pick(grouped, "Black", "selection_rate", "value") == min(sel_grouped)
)

# a group's TPR and FPR, and those pooled over all groups
group_rates <- function(x, g = NULL) {
  i <- if (is.null(g)) rep(TRUE, x$n) else x$protected == g
  p <- x$labels[i] == 1L
  s <- x$predicted_class[i] == 1L
  c(tpr = sum(s & p) / sum(p), fpr = sum(s & !p) / sum(!p))
}
# the cost the search minimizes for a group: the absolute gaps of its TPR
# and FPR to those pooled over all groups at the threshold of 0.3
eo_cost <- function(x, at_start, g) {
  sum(abs(group_rates(x, g) - group_rates(at_start)))
}
dev_one <- fairness_data(risk_dev, bw_dev$low, bw_dev$race, threshold = 0.3)
dev_by_group <- fairness_data(risk_dev, bw_dev$low, bw_dev$race,
                              threshold = mit$thresholds)
held_other <- bw$race[!dev] == "Other"
stopifnot(
  near(group_rates(at_one)[["tpr"]], 0.4),
  near(group_rates(at_one)[["fpr"]], 0.344),
  near(group_rates(at_one, "Black")[["fpr"]], 0.571),
  near(group_rates(by_group, "Black")[["fpr"]], 0.286),
  group_rates(at_one, "Black")[["tpr"]] == 0.5,
  group_rates(by_group, "Black")[["tpr"]] == 0.5,
  near(group_rates(at_one, "Other")[["tpr"]], 0.25),
  near(group_rates(by_group, "Other")[["tpr"]], 0.667),
  near(group_rates(at_one, "Other")[["fpr"]], 0.273),
  near(group_rates(by_group, "Other")[["fpr"]], 0.591),
  near(group_rates(dev_one, "Other")[["fpr"]], 0.2),
  near(group_rates(dev_by_group, "Other")[["fpr"]], 0.35),
  group_rates(dev_by_group, "Other")[["tpr"]] ==
    group_rates(dev_one, "Other")[["tpr"]],
  sum(held_other) == 34L,
  sum(held_other & risk_held >= 0.25 & risk_held < 0.3) == 12L,
  sum(bw_dev$race == "Other") == 33L,
  sum(bw_dev$race == "Other" & risk_dev >= 0.25 & risk_dev < 0.3) == 3L,
  near(eo_cost(at_one, at_one, "Black"), 0.33, 5e-3),
  near(eo_cost(by_group, at_one, "Black"), 0.16, 5e-3),
  near(eo_cost(at_one, at_one, "Other"), 0.22, 5e-3),
  near(eo_cost(by_group, at_one, "Other"), 0.51, 5e-3),
  eo_cost(dev_by_group, dev_one, "Black") < eo_cost(dev_one, dev_one, "Black"),
  eo_cost(dev_by_group, dev_one, "Other") < eo_cost(dev_one, dev_one, "Other")
)

# hypertension: every case in the development half had a low birth weight
ht_dev <- bw_dev$ht == 1L
ht_held <- bw$ht[!dev] == 1L
stopifnot(
  sum(ht_dev) == 4L,
  all(bw_dev$low[ht_dev] == 1L),
  all(stats::fitted(fit_dev)[ht_dev] > 0.999),
  sum(ht_held) == 8L,
  all(risk_held[ht_held] > 0.999),
  sum(bw$low[!dev][ht_held] == 0L) == 5L
)

