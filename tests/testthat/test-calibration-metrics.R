# Maximum likelihood for a logistic model by Newton's method, without glm().
# `x` is the design matrix; `offset` is added to the linear predictor.
newton_logit <- function(x, y, offset = 0, iter = 60) {
  beta <- rep(0, ncol(x))
  for (i in seq_len(iter)) {
    mu <- stats::plogis(drop(x %*% beta) + offset)
    info <- crossprod(x, x * (mu * (1 - mu)))
    beta <- beta + drop(solve(info, crossprod(x, y - mu)))
  }
  list(coef = beta, mu = stats::plogis(drop(x %*% beta) + offset))
}

# Intercept with offset logit(p) and slope on logit(p), with the standard
# errors from the information: 1 / sqrt(S0) and sqrt(S0 / (S0 S2 - S1^2)),
# S_k being the sum of mu (1 - mu) logit(p)^k.
newton_calibration <- function(p, y) {
  lp <- stats::qlogis(p)
  f0 <- newton_logit(matrix(1, length(y), 1), y, offset = lp)
  f1 <- newton_logit(cbind(1, lp), y)
  w <- f1$mu * (1 - f1$mu)
  s0 <- sum(w)
  s1 <- sum(w * lp)
  s2 <- sum(w * lp^2)
  list(intercept = f0$coef,
       intercept_se = 1 / sqrt(sum(f0$mu * (1 - f0$mu))),
       slope = unname(f1$coef[2]),
       slope_se = sqrt(s0 / (s0 * s2 - s1^2)))
}

# Outcomes whose true risk has logit a + b * logit(p)
draw_outcomes <- function(p, a, b) {
  stats::rbinom(length(p), 1, stats::plogis(a + b * stats::qlogis(p)))
}

cal_row <- function(cm, group, metric) {
  cm[cm$group == group & cm$metric == metric, ]
}

test_that("O/E and its interval match a hand computation", {
  # A: 2 events among 4 records, predictions summing to 2
  # B: 3 events among 8 records, predictions summing to 2.4
  y <- c(1, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0, 0)
  p <- c(0.5, 0.25, 0.75, 0.5, 0.6, 0.5, 0.4, 0.3, 0.2, 0.2, 0.1, 0.1)
  g <- rep(c("A", "B"), c(4, 8))
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))
  z <- 1.959963984540054

  a <- cal_row(cm, "A", "oe_ratio")
  expect_equal(a$value, 1)
  # exp(0 -+ z * sqrt((1 - 2 / 4) / 2)), the standard error being 0.5
  expect_equal(a$ci_lower, exp(-z * 0.5))
  expect_equal(a$ci_upper, exp(z * 0.5))
  expect_equal(c(a$ci_lower, a$ci_upper), c(0.3753, 2.6645), tolerance = 1e-4)
  expect_identical(c(a$n, a$events), c(4L, 2L))
  expect_equal(a$expected, 2)

  b <- cal_row(cm, "B", "oe_ratio")
  expect_equal(b$value, 1.25)
  se_b <- sqrt((1 - 3 / 8) / 3)
  expect_equal(se_b, 0.4564355, tolerance = 1e-6)
  expect_equal(b$ci_lower, 1.25 * exp(-z * se_b))
  expect_equal(b$ci_upper, 1.25 * exp(z * se_b))
  expect_identical(c(b$n, b$events), c(8L, 3L))
  expect_equal(b$expected, 2.4)

  # ratio of the two O/E ratios; the variances of the logs add
  expect_equal(b$ratio, 1.25)
  se_ratio <- sqrt(0.25 + 5 / 24)
  expect_equal(b$ratio_lower, 1.25 * exp(-z * se_ratio))
  expect_equal(b$ratio_upper, 1.25 * exp(z * se_ratio))
  expect_equal(c(b$ratio_lower, b$ratio_upper), c(0.3316, 4.7120),
               tolerance = 1e-4)
  # the reference group is compared with itself
  expect_equal(a$ratio, 1)
  expect_true(is.na(a$ratio_lower) && is.na(a$ratio_upper))
  # O/E ratios are compared by their ratio only
  expect_true(is.na(a$difference) && is.na(b$difference))
})

test_that("the result has the columns of fairness_metrics and its own class", {
  withr::local_seed(3)
  p <- stats::rbeta(240, 2, 4)
  y <- draw_outcomes(p, 0, 1)
  g <- rep(c("A", "B", "C"), 80)
  fd <- fairness_data(p, y, g, reference_group = "B")
  cm <- calibration_metrics(fd)

  expect_s3_class(cm, "calibration_metrics")
  expect_s3_class(cm, "tbl_df")
  expect_false(inherits(cm, "fairness_metrics"))
  expect_identical(names(cm), c(
    "group", "metric", "value", "ci_lower", "ci_upper", "ratio",
    "difference", "n", "events", "expected", "status", "reason",
    "ci_reason", "ratio_lower", "ratio_upper", "difference_lower",
    "difference_upper"
  ))
  expect_identical(cm$group, rep(c("A", "B", "C"), each = 3))
  expect_identical(cm$metric, rep(c("oe_ratio", "calibration_intercept",
                                    "calibration_slope"), 3))
  expect_identical(attr(cm, "reference_group"), "B")
  expect_identical(attr(cm, "ci_level"), 0.95)
  expect_true(all(cm$status == "ok"))
  expect_true(all(is.na(cm$reason)))
  expect_true(all(is.na(cm$ci_reason)))
  expect_identical(cm$n, rep(80L, 9))
  expect_identical(cm$events,
                   rep(as.integer(tapply(y, g, sum)), each = 3))
  expect_equal(cm$expected, rep(as.numeric(tapply(p, g, sum)), each = 3))
  expect_true(all(cm$ci_lower < cm$value & cm$value < cm$ci_upper))
  expect_match(cli::cli_fmt(capture.output(print(cm))), "reference: B",
               all = FALSE)

  expect_error(calibration_metrics(list()), "fairness_data")
  expect_error(calibration_metrics(fd, ci_level = 1), "ci_level")
  expect_error(calibration_metrics(fd, ci_level = c(0.9, 0.95)), "ci_level")
})

test_that("intercept and slope equal Newton's solution and derived errors", {
  withr::local_seed(21)
  p <- c(stats::rbeta(150, 2, 5), stats::rbeta(110, 3, 3))
  g <- rep(c("A", "B"), c(150, 110))
  y <- c(draw_outcomes(p[g == "A"], 0.3, 0.8),
         draw_outcomes(p[g == "B"], -0.2, 1.2))
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"),
                            ci_level = 0.9)
  z <- stats::qnorm(0.95)
  expect_identical(attr(cm, "ci_level"), 0.9)

  # the standard errors come from the information at the fitted
  # probabilities, so the limits agree as closely as the estimates
  ref <- list()
  for (grp in c("A", "B")) {
    nc <- newton_calibration(p[g == grp], y[g == grp])
    ref[[grp]] <- nc
    int <- cal_row(cm, grp, "calibration_intercept")
    expect_equal(int$value, nc$intercept, tolerance = 1e-7)
    expect_equal(int$ci_lower, nc$intercept - z * nc$intercept_se,
                 tolerance = 1e-8)
    expect_equal(int$ci_upper, nc$intercept + z * nc$intercept_se,
                 tolerance = 1e-8)
    slope <- cal_row(cm, grp, "calibration_slope")
    expect_equal(slope$value, nc$slope, tolerance = 1e-7)
    expect_equal(slope$ci_lower, nc$slope - z * nc$slope_se, tolerance = 1e-8)
    expect_equal(slope$ci_upper, nc$slope + z * nc$slope_se, tolerance = 1e-8)
    expect_true(is.na(int$ratio) && is.na(slope$ratio))
  }

  # differences to the reference: the two variances add
  for (m in c("intercept", "slope")) {
    row <- cal_row(cm, "B", paste0("calibration_", m))
    d <- ref$B[[m]] - ref$A[[m]]
    se <- sqrt(ref$A[[paste0(m, "_se")]]^2 + ref$B[[paste0(m, "_se")]]^2)
    expect_equal(row$difference, d, tolerance = 1e-6)
    expect_equal(row$difference_lower, d - z * se, tolerance = 1e-8)
    expect_equal(row$difference_upper, d + z * se, tolerance = 1e-8)
    expect_true(is.na(row$ratio_lower) && is.na(row$ratio_upper))
    own <- cal_row(cm, "A", paste0("calibration_", m))
    expect_equal(own$difference, 0)
    expect_true(is.na(own$difference_lower) && is.na(own$difference_upper))
  }
})

test_that("known intercepts and slopes are recovered in large groups", {
  # 20,000 records per group. The standard errors are about 0.016 for the
  # intercept and 0.02 for the slope, so 0.06 is three to four of them.
  withr::local_seed(77)
  n <- 20000
  p <- stats::rbeta(3 * n, 2, 4)
  g <- rep(c("A", "B", "C"), each = n)
  y <- c(draw_outcomes(p[g == "A"], 0, 1),
         draw_outcomes(p[g == "B"], 0.4, 1),
         draw_outcomes(p[g == "C"], -0.3, 0.7))
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))
  value <- function(group, metric) cal_row(cm, group, metric)$value

  # with a slope of 1 the intercept with offset is the shift a
  expect_lt(abs(value("A", "calibration_intercept") - 0), 0.06)
  expect_lt(abs(value("B", "calibration_intercept") - 0.4), 0.06)
  expect_lt(abs(value("A", "calibration_slope") - 1), 0.06)
  expect_lt(abs(value("B", "calibration_slope") - 1), 0.06)
  # the slope is recovered whatever the shift
  expect_lt(abs(value("C", "calibration_slope") - 0.7), 0.06)
  expect_lt(abs(cal_row(cm, "C", "calibration_slope")$difference + 0.3), 0.06)
  expect_lt(abs(cal_row(cm, "B", "calibration_intercept")$difference - 0.4),
            0.06)
  # O/E is the ratio of the mean true risk to the mean prediction
  for (grp in c("A", "B", "C")) {
    i <- g == grp
    a <- c(A = 0, B = 0.4, C = -0.3)[[grp]]
    b <- c(A = 1, B = 1, C = 0.7)[[grp]]
    truth <- sum(stats::plogis(a + b * stats::qlogis(p[i]))) / sum(p[i])
    expect_equal(value(grp, "oe_ratio"), truth, tolerance = 0.03)
  }
})

test_that("the three intervals cover the truth at the expected rate", {
  skip_on_cran()
  # 500 sets of outcomes for 400 fixed predictions per group. A count of
  # covering intervals is Binomial(500, c) and must lie in the central 99.8%
  # of that distribution. For intercept, slope and their differences c is
  # 0.95 (459 to 489 of 500). For O/E the interval uses the binomial
  # variance n P (1 - P), an upper bound of the true variance when risks
  # differ, so c is 2 pnorm(z sqrt(n P (1 - P) / sum(risk (1 - risk)))) - 1,
  # 0.96 here, and 0.95 again when every record has the same risk.
  n_sim <- 500
  n <- 400
  z <- stats::qnorm(0.975)
  withr::local_seed(5)
  p <- stats::rbeta(2 * n, 2, 5)
  g <- rep(c("A", "B"), each = n)
  lp <- stats::qlogis(p)
  a <- c(A = 0, B = 0.3)
  risk <- stats::plogis(rep(a, each = n) + lp)
  oe_truth <- tapply(risk, g, sum) / tapply(p, g, sum)

  hits <- matrix(0L, 3, 3, dimnames = list(
    c("oe_ratio", "calibration_intercept", "calibration_slope"),
    c("A", "B", "B_vs_A")
  ))
  for (s in seq_len(n_sim)) {
    y <- stats::rbinom(2 * n, 1, risk)
    cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))
    stopifnot(all(cm$status == "ok"))
    for (grp in c("A", "B")) {
      rows <- cm[cm$group == grp, ]
      target <- c(oe_truth[[grp]], a[[grp]], 1)
      hits[, grp] <- hits[, grp] +
        (rows$ci_lower <= target & target <= rows$ci_upper)
    }
    b <- cm[cm$group == "B", ]
    hits[1, 3] <- hits[1, 3] +
      (b$ratio_lower[1] <= oe_truth[["B"]] / oe_truth[["A"]] &&
         oe_truth[["B"]] / oe_truth[["A"]] <= b$ratio_upper[1])
    hits[2, 3] <- hits[2, 3] +
      (b$difference_lower[2] <= 0.3 && 0.3 <= b$difference_upper[2])
    hits[3, 3] <- hits[3, 3] +
      (b$difference_lower[3] <= 0 && 0 <= b$difference_upper[3])
  }

  nominal <- stats::qbinom(c(0.001, 0.999), n_sim, 0.95)
  expect_identical(nominal, c(459, 489))
  wald <- hits[c("calibration_intercept", "calibration_slope"), ]
  expect_true(all(wald >= nominal[1] & wald <= nominal[2]))

  expected_oe <- vapply(c("A", "B"), function(grp) {
    r <- risk[g == grp]
    2 * stats::pnorm(z * sqrt(n * mean(r) * (1 - mean(r)) /
                                sum(r * (1 - r)))) - 1
  }, numeric(1))
  expect_true(all(expected_oe > 0.955 & expected_oe < 0.97))
  for (grp in c("A", "B")) {
    range_oe <- stats::qbinom(c(0.001, 0.999), n_sim, expected_oe[[grp]])
    expect_true(hits["oe_ratio", grp] >= range_oe[1] &&
                  hits["oe_ratio", grp] <= range_oe[2])
  }
  # the ratio of two conservative intervals is conservative too
  expect_true(hits["oe_ratio", "B_vs_A"] >= nominal[1])

  # equal risk for every record: the event count is binomial
  withr::local_seed(6)
  flat <- 0L
  for (s in seq_len(n_sim)) {
    y <- stats::rbinom(2 * n, 1, 0.3)
    cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))
    row <- cal_row(cm, "A", "oe_ratio")
    target <- 0.3 * n / sum(p[g == "A"])
    flat <- flat + (row$ci_lower <= target && target <= row$ci_upper)
  }
  expect_true(flat >= nominal[1] && flat <= nominal[2])
})

test_that("predictions of 0 or 1 leave O/E but no intercept or slope", {
  withr::local_seed(9)
  p <- stats::rbeta(120, 2, 3)
  g <- rep(c("A", "B"), 60)
  y <- draw_outcomes(p, 0, 1)
  p[g == "B"][1:2] <- c(0, 1)
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))

  b <- cm[cm$group == "B", ]
  expect_identical(b$status, c("ok", "not_estimable", "not_estimable"))
  expect_true(all(is.na(b$value[2:3])))
  expect_match(b$reason[2:3], "exactly 0 or 1")
  expect_true(is.na(b$reason[1]))
  expect_equal(b$value[1], sum(y[g == "B"]) / sum(p[g == "B"]))
  expect_false(is.na(b$ci_lower[1]))
  expect_false(is.na(b$ratio_lower[1]))
  # nothing to compare for the two metrics that are missing
  expect_true(all(is.na(b$difference[2:3])))
  expect_true(all(is.na(b$difference_lower[2:3])))
  expect_true(all(cm$status[cm$group == "A"] == "ok"))
  expect_match(cli::cli_fmt(capture.output(print(cm))), "not estimable",
               all = FALSE)

  # the same in the reference group empties the comparisons with it
  cm_b <- calibration_metrics(fairness_data(p, y, g, reference_group = "B"))
  a <- cm_b[cm_b$group == "A", ]
  expect_identical(a$status, rep("ok", 3))
  expect_false(is.na(a$ratio[1]))
  expect_true(all(is.na(a$difference[2:3])))
  expect_true(all(is.na(a$difference_upper[2:3])))
})

test_that("a group without events or without non-events gives no number", {
  withr::local_seed(10)
  p <- stats::rbeta(90, 2, 3)
  g <- rep(c("A", "B", "C"), each = 30)
  y <- draw_outcomes(p, 0, 1)
  y[g == "B"] <- 0L
  y[g == "C"] <- 1L
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))

  b <- cm[cm$group == "B", ]
  expect_true(all(is.na(b$value)))
  expect_identical(b$status, rep("not_estimable", 3))
  expect_identical(b$reason, rep("no events in this group", 3))
  expect_identical(b$events, rep(0L, 3))
  expect_identical(b$n, rep(30L, 3))

  cc <- cm[cm$group == "C", ]
  expect_true(all(is.na(cc$value)))
  expect_identical(cc$reason, rep("no non-events in this group", 3))
  expect_identical(cc$events, rep(30L, 3))

  for (col in c("ci_lower", "ci_upper", "ratio", "ratio_lower", "ratio_upper",
                "difference", "difference_lower", "difference_upper")) {
    expect_true(all(is.na(b[[col]])))
    expect_true(all(is.na(cc[[col]])))
  }
  expect_true(all(cm$status[cm$group == "A"] == "ok"))
})

test_that("a slope that does not exist is not estimable, with the reason", {
  # B: the outcome is separated by the predictions, so the slope is infinite
  # C: all predictions are equal, so there is no slope
  p <- c(0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.5, 0.35,
         0.1, 0.2, 0.3, 0.6, 0.7, 0.9,
         rep(0.4, 6))
  y <- c(0, 1, 0, 1, 0, 1, 1, 0,
         0, 0, 0, 1, 1, 1,
         0, 1, 0, 0, 1, 0)
  g <- rep(c("A", "B", "C"), c(8, 6, 6))
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))

  expect_true(all(cm$status[cm$group == "A"] == "ok"))

  b <- cal_row(cm, "B", "calibration_slope")
  expect_true(is.na(b$value))
  expect_identical(b$status, "not_estimable")
  expect_match(b$reason, "separate")
  # the intercept with offset exists: B has events and non-events
  expect_identical(cal_row(cm, "B", "calibration_intercept")$status, "ok")
  expect_identical(cal_row(cm, "B", "oe_ratio")$status, "ok")

  cc <- cal_row(cm, "C", "calibration_slope")
  expect_true(is.na(cc$value))
  expect_match(cc$reason, "all equal")
  c_int <- cal_row(cm, "C", "calibration_intercept")
  expect_identical(c_int$status, "ok")
  # 2 events among 6 at a prediction of 0.4: logit(1/3) - logit(0.4)
  expect_equal(c_int$value, stats::qlogis(1 / 3) - stats::qlogis(0.4),
               tolerance = 1e-6)

  # outcomes separated the other way round: the slope would be minus infinity
  y_rev <- y
  y_rev[g == "B"] <- 1 - y[g == "B"]
  cm_rev <- calibration_metrics(fairness_data(p, y_rev, g,
                                              reference_group = "A"))
  expect_match(cal_row(cm_rev, "B", "calibration_slope")$reason, "separate")

  # a tie at the boundary is separation as well
  p_tie <- p
  p_tie[g == "B"] <- c(0.1, 0.2, 0.5, 0.5, 0.7, 0.9)
  cm_tie <- calibration_metrics(fairness_data(p_tie, y, g,
                                              reference_group = "A"))
  expect_match(cal_row(cm_tie, "B", "calibration_slope")$reason, "separate")
})

test_that("predictions that are all zero have no O/E", {
  p <- c(0.2, 0.3, 0.4, 0.6, 0.7, 0.8, rep(0, 6))
  y <- c(0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0)
  g <- rep(c("A", "B"), each = 6)
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))
  b <- cm[cm$group == "B", ]
  expect_true(all(is.na(b$value)))
  expect_match(b$reason[1], "sum of the predictions is zero")
  expect_match(b$reason[2:3], "exactly 0 or 1")
})

test_that("intercept and slope have no interval with under 10 events", {
  # 40 records per group: A 20 events, B 9, C 31 (so 9 non-events), and D
  # 10, the smallest count that still gets intervals
  withr::local_seed(14)
  p <- stats::rbeta(160, 2, 3)
  g <- rep(c("A", "B", "C", "D"), each = 40)
  events <- c(A = 20, B = 9, C = 31, D = 10)
  y <- unlist(lapply(events, function(k) {
    out <- integer(40)
    out[sample.int(40, k)] <- 1L
    out
  }), use.names = FALSE)
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))
  fit <- cm$metric != "oe_ratio"
  expect_identical(names(cm)[12:13], c("reason", "ci_reason"))
  expect_true(all(cm$status == "ok"))
  expect_false(anyNA(cm$value))

  for (grp in c("A", "D")) {
    rows <- cm[cm$group == grp & fit, ]
    expect_false(anyNA(c(rows$ci_lower, rows$ci_upper)), info = grp)
    expect_true(all(is.na(rows$ci_reason)), info = grp)
  }
  b <- cm[cm$group == "B" & fit, ]
  expect_true(all(is.na(b$ci_lower) & is.na(b$ci_upper)))
  expect_identical(b$ci_reason, rep("fewer than 10 events in this group", 2))
  # the estimates and their differences stay; the limits of the
  # differences go with the interval of the group
  expect_false(anyNA(b$difference))
  expect_true(all(is.na(b$difference_lower) & is.na(b$difference_upper)))
  cc <- cm[cm$group == "C" & fit, ]
  expect_true(all(is.na(cc$ci_lower) & is.na(cc$ci_upper)))
  expect_identical(cc$ci_reason,
                   rep("fewer than 10 non-events in this group", 2))
  d <- cm[cm$group == "D" & fit, ]
  expect_false(anyNA(c(d$difference_lower, d$difference_upper)))
  # O/E keeps its intervals in every group
  oe <- cm[cm$metric == "oe_ratio", ]
  expect_false(anyNA(c(oe$ci_lower, oe$ci_upper)))
  expect_true(all(is.na(oe$ci_reason)))
  expect_false(anyNA(oe$ratio_lower[oe$group != "A"]))
  # printing says so
  expect_match(cli::cli_fmt(capture.output(print(cm))),
               "4 rows with limits left out, see ci_reason", all = FALSE)

  # against B as the reference the other groups keep their own intervals
  # but not the limits of their comparisons
  cm_b <- calibration_metrics(fairness_data(p, y, g, reference_group = "B"))
  d_b <- cm_b[cm_b$group == "D" & cm_b$metric != "oe_ratio", ]
  expect_false(anyNA(c(d_b$ci_lower, d_b$ci_upper)))
  expect_true(all(is.na(d_b$difference_lower) & is.na(d_b$difference_upper)))
  expect_identical(d_b$ci_reason,
                   rep("fewer than 10 events in the reference group", 2))
  # C has too few non-events, and B, now the reference, too few events
  c_b <- cm_b[cm_b$group == "C" & cm_b$metric != "oe_ratio", ]
  expect_identical(c_b$ci_reason, rep(paste(
    "fewer than 10 events in the reference group and fewer than 10",
    "non-events in this group"
  ), 2))
})

# Labels with exactly the named number of events in each group of 40
# records, at random positions
events_per_group <- function(events) {
  unlist(lapply(events, function(k) {
    out <- integer(40)
    out[sample.int(40, k)] <- 1L
    out
  }), use.names = FALSE)
}

test_that("a count too low in both groups is said to be in either group", {
  # A, the reference, has 6 events and B 5, both among 40 records
  withr::local_seed(15)
  p <- stats::rbeta(80, 2, 3)
  g <- rep(c("A", "B"), each = 40)
  y <- events_per_group(c(6, 5))
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))
  fit <- cm$metric != "oe_ratio"
  expect_false(anyNA(cm$value))
  expect_identical(cm$ci_reason[cm$group == "A" & fit],
                   rep("fewer than 10 events in this group", 2))
  b <- cm[cm$group == "B" & fit, ]
  expect_identical(b$ci_reason,
                   rep("fewer than 10 events in either group", 2))
  expect_true(all(is.na(c(b$ci_lower, b$difference_lower))))

  # 12 records per group, with too few of both outcomes in both groups
  withr::local_seed(16)
  p2 <- stats::rbeta(24, 2, 3)
  y2 <- rep(c(1L, 0L, 0L, 1L, 0L, 1L), 4)
  g2 <- rep(c("A", "B"), each = 12)
  cm2 <- calibration_metrics(fairness_data(p2, y2, g2, reference_group = "A"))
  expect_false(anyNA(cm2$value))
  expect_identical(
    cm2$ci_reason[cm2$group == "B" & cm2$metric != "oe_ratio"],
    rep(paste("fewer than 10 events and fewer than 10 non-events in",
              "either group"), 2)
  )
})

test_that("intercept and slope keep their interval with 10 non-events", {
  # 40 records per group: B has 30 events and so 10 non-events, the
  # fewest that still get intervals; C has 9
  withr::local_seed(17)
  p <- stats::rbeta(120, 3, 2)
  g <- rep(c("A", "B", "C"), each = 40)
  y <- events_per_group(c(A = 20, B = 30, C = 31))
  cm <- calibration_metrics(fairness_data(p, y, g, reference_group = "A"))
  fit <- cm$metric != "oe_ratio"
  expect_false(anyNA(cm$value))
  b <- cm[cm$group == "B" & fit, ]
  expect_true(all(is.na(b$ci_reason)))
  expect_false(anyNA(c(b$ci_lower, b$ci_upper, b$difference_lower,
                       b$difference_upper)))
  cc <- cm[cm$group == "C" & fit, ]
  expect_identical(cc$ci_reason,
                   rep("fewer than 10 non-events in this group", 2))
})
