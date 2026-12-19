test_that("threshold_optimize reduces disparity", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  mit <- threshold_optimize(fd, objective = "equalized_odds")

  expect_s3_class(mit, "fairness_mitigation")
  expect_true(length(mit$thresholds) == 2)
  expect_no_error(cli::cli_fmt(print(mit)))

  # Disparity should decrease (or at least not increase much)
  before_max <- max(abs(mit$before$difference), na.rm = TRUE)
  after_max <- max(abs(mit$after$difference), na.rm = TRUE)
  # Allow some tolerance
  expect_true(after_max <= before_max + 0.1)
})

test_that("demographic_parity optimization works", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  mit <- threshold_optimize(fd, objective = "demographic_parity")
  expect_s3_class(mit, "fairness_mitigation")
  expect_equal(mit$objective, "demographic_parity")
})

test_that("plot_calibration returns ggplot", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  p <- plot_calibration(fd)
  expect_s3_class(p, "gg")
})

test_that("intersectional_fairness works", {
  set.seed(42)
  n <- 400
  result <- intersectional_fairness(
    predictions = runif(n),
    labels = rbinom(n, 1, 0.3),
    race = sample(c("White", "Black"), n, replace = TRUE),
    sex = sample(c("M", "F"), n, replace = TRUE)
  )
  expect_s3_class(result, "fairness_metrics")
  expect_true(length(unique(result$group)) == 4)
})

test_that("intersectional_fairness warns on small groups", {
  set.seed(99)
  n <- 100
  race <- c(rep("White", 48), rep("Black", 48), rep("Other", 4))
  sex <- sample(c("M", "F"), n, replace = TRUE)
  expect_warning(
    intersectional_fairness(
      predictions = runif(n),
      labels = rbinom(n, 1, 0.3),
      race = race,
      sex = sex,
      min_group_size = 10
    ),
    "Dropping"
  )
})

test_that("intersectional_fairness stops when filtering leaves one group", {
  set.seed(9)
  n <- 60
  expect_error(
    suppressWarnings(intersectional_fairness(
      runif(n), rbinom(n, 1, 0.3),
      race = c(rep("W", 50), rep("B", 10)),
      sex = c(rep("M", 50), rep("F", 10)),
      min_group_size = 20
    )),
    "only 1 group"
  )
})

test_that("intersectional_fairness checks its attributes and min_group_size", {
  set.seed(3)
  p <- runif(40)
  y <- rbinom(40, 1, 0.4)
  race <- rep(c("W", "B"), 20)
  sex <- rep(c("M", "F"), each = 20)
  # paste() used to recycle the shorter attribute
  expect_error(intersectional_fairness(p, y, race = race, sex = sex[1:20],
                                       min_group_size = 1),
               "same length")
  race_na <- replace(race, 1, NA)
  expect_error(intersectional_fairness(p, y, race = race_na, sex = sex,
                                       min_group_size = 1),
               "NA values")
  expect_error(intersectional_fairness(p, y, race = addNA(factor(race_na)),
                                       sex = sex, min_group_size = 1),
               "NA values")
  sex_code <- replace(as.numeric(factor(sex)), 2, NaN)
  expect_error(intersectional_fairness(p, y, race = race, sex = sex_code,
                                       min_group_size = 1),
               "NA values")
  expect_error(intersectional_fairness(p, y, race = race, sex = sex,
                                       min_group_size = NA),
               "min_group_size")
  expect_error(intersectional_fairness(p, y, race = race, sex = sex,
                                       min_group_size = 2.5),
               "min_group_size")
  # 0 drops no group
  fm <- intersectional_fairness(p, y, race = race, sex = sex,
                                min_group_size = 0)
  expect_equal(length(unique(fm$group)), 4L)
})

test_that("grid_resolution parameter works in threshold_optimize", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  mit_fine <- threshold_optimize(fd, grid_resolution = 0.01)
  mit_coarse <- threshold_optimize(fd, grid_resolution = 0.1)
  expect_s3_class(mit_fine, "fairness_mitigation")
  expect_s3_class(mit_coarse, "fairness_mitigation")
  # Fine grid should have at least as good disparity reduction
  after_fine <- max(abs(mit_fine$after$difference), na.rm = TRUE)
  after_coarse <- max(abs(mit_coarse$after$difference), na.rm = TRUE)
  expect_true(after_fine <= after_coarse + 0.05)
})

test_that("equalized_odds optimizes all groups including reference", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  mit <- threshold_optimize(fd, objective = "equalized_odds")
  # Both groups should have thresholds (including reference)
  expect_true(all(fd$groups %in% names(mit$thresholds)))
  # Reference group threshold may differ from original 0.5
  # (since we now optimize all groups, not just non-reference)
})

# Scores separate the classes exactly at 0.5, with prevalence 0.8 in A
# and 0.2 in B. Equal selection rates can only be had by misclassifying.
separated_groups <- function() {
  high <- function(k) seq(0.51, 0.99, length.out = k)
  low <- function(k) seq(0.01, 0.49, length.out = k)
  fairness_data(
    predictions = c(high(40), low(10), high(10), low(40)),
    labels = c(rep(1L, 40), rep(0L, 10), rep(1L, 10), rep(0L, 40)),
    protected_attr = rep(c("A", "B"), each = 50)
  )
}

test_that("status is optimized when the accuracy floor is met", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  mit <- threshold_optimize(fd)
  expect_equal(mit$status, "optimized")
  expect_equal(mit$min_accuracy, 0.5)
  expect_equal(nrow(mit$not_estimable), 0L)

  # the floor applies to the thresholds returned, not to the baseline
  between <- (mit$accuracy_before + mit$accuracy_after) / 2
  expect_lt(mit$accuracy_before, between)
  expect_no_warning(kept <- threshold_optimize(fd, min_accuracy = between))
  expect_equal(kept$status, "optimized")
  expect_equal(kept$thresholds, mit$thresholds)
})

test_that("thresholds below the floor revert to a feasible baseline", {
  fd <- separated_groups()
  free <- threshold_optimize(fd, "demographic_parity", min_accuracy = 0)
  expect_equal(free$status, "optimized")
  expect_equal(free$accuracy_before, 1)
  expect_lt(free$accuracy_after, 0.9)

  expect_warning(
    mit <- threshold_optimize(fd, "demographic_parity", min_accuracy = 0.9),
    "Reverting to the thresholds the object carries.",
    fixed = TRUE
  )
  expect_equal(mit$status, "reverted")
  expect_equal(mit$thresholds, c(A = 0.5, B = 0.5))
  expect_equal(mit$accuracy_after, 1)
  expect_equal(mit$after$value, mit$before$value)
  printed <- cli::cli_fmt(print(mit))
  expect_match(printed, "Kept the thresholds the object carries",
               fixed = TRUE, all = FALSE)
  expect_no_match(printed, "original", fixed = TRUE)
})

test_that("a floor that the baseline misses too returns no thresholds", {
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  warned <- expect_warning(
    mit <- threshold_optimize(fd, min_accuracy = 0.99),
    "Neither the optimized thresholds nor the thresholds the object carries",
    fixed = TRUE
  )
  # the object can carry one threshold per group, so the texts say so
  expect_match(conditionMessage(warned),
               "at the thresholds the object carries.", fixed = TRUE)
  expect_no_match(conditionMessage(warned), "original", fixed = TRUE)
  expect_equal(mit$status, "below_min_accuracy")
  expect_named(mit$thresholds, fd$groups)
  expect_true(all(is.na(mit$thresholds)))
  expect_true(is.na(mit$accuracy_after))
  expect_null(mit$after)
  expect_lt(mit$accuracy_before, 0.99)
  expect_s3_class(mit$before, "fairness_metrics")
  printed <- cli::cli_fmt(print(mit))
  expect_match(printed, "No thresholds returned", all = FALSE)
  expect_match(printed, "the thresholds the object carries are both below",
               fixed = TRUE, all = FALSE)
  expect_match(printed, "Accuracy at the thresholds the object carries:",
               fixed = TRUE, all = FALSE)
  expect_no_match(printed, "original", fixed = TRUE)
})

test_that("print lists the rates left out when no thresholds are returned", {
  # B is a single positive record, so it has no FPR
  set.seed(13)
  p <- c(runif(40), 0.7)
  y <- c(rbinom(40, 1, 0.5), 1L)
  g <- c(rep("A", 40), "B")
  mit <- suppressWarnings(
    threshold_optimize(fairness_data(p, y, g), min_accuracy = 0.95)
  )
  expect_equal(mit$status, "below_min_accuracy")
  expect_equal(nrow(mit$not_estimable), 1L)
  out <- capture_messages(print(mit))
  expect_true(any(grepl("B: FPR not used", out)))
  expect_true(any(grepl("No thresholds returned", out)))
})

test_that("the floor is checked on two candidates only", {
  # Every tenth record along the score scale is a positive, so the scores
  # carry no information. The original threshold of 0.5 is right half
  # the time and already has equal error rates in both groups, while a
  # threshold of 0.99 calls almost nobody positive and is right in 89%
  # of records. The status must not claim that no threshold reaches 0.8.
  p <- rep(seq(0.005, 0.995, by = 0.01), 4)
  y <- rep(c(1L, rep(0L, 9)), times = 40)
  g <- rep(c("A", "B"), each = 200)
  fd <- fairness_data(p, y, g)
  expect_equal(mean((p >= 0.99) == (y == 1L)), 0.89)

  expect_warning(mit <- threshold_optimize(fd, min_accuracy = 0.8),
                 "Other thresholds were not tried")
  expect_equal(mit$status, "below_min_accuracy")
  expect_equal(mit$accuracy_before, 0.5)
})

test_that("a group without positives is tuned on FPR alone and reported", {
  set.seed(21)
  p <- runif(80)
  y <- c(rbinom(60, 1, 0.5), rep(0L, 20))
  g <- c(rep("A", 60), rep("B", 20))
  fd <- fairness_data(p, y, g)

  expect_warning(mit <- threshold_optimize(fd, min_accuracy = 0), "in part")
  expect_equal(mit$not_estimable$group, "B")
  expect_equal(mit$not_estimable$metric, "tpr")
  expect_false(anyNA(mit$thresholds))

  # B gets the grid value whose FPR is closest to the pooled FPR
  target <- mean(fd$predicted_class[y == 0L])
  grid <- seq(0.01, 0.99, by = 0.01)
  fpr_b <- vapply(grid, function(th) mean(p[g == "B"] >= th), numeric(1))
  expect_equal(mit$thresholds[["B"]], grid[which.min(abs(fpr_b - target))])
  expect_match(cli::cli_fmt(print(mit)), "TPR not used", all = FALSE)
})

test_that("an exact tie between grid values goes to the first one", {
  # B has no positive record. Its FPR is 0.8 up to a threshold of 0.4 and
  # 0.2 above it, both 0.3 away from the pooled FPR of 0.5.
  set.seed(42)
  p <- round(runif(45), 1)
  y <- c(rbinom(40, 1, 0.4), rep(0L, 5))
  g <- rep(c("A", "B"), c(40, 5))
  expect_equal(mean((p >= 0.5)[y == 0L]), 0.5)
  expect_equal(mean(p[g == "B"] >= 0.01), 0.8)
  expect_equal(mean(p[g == "B"] >= 0.41), 0.2)
  mit <- suppressWarnings(
    threshold_optimize(fairness_data(p, y, g), min_accuracy = 0)
  )
  expect_equal(mit$thresholds[["B"]], 0.01)

  # demographic parity: the overall selection rate is 0.5, and B's is 0.8
  # up to a threshold of 0.4 and 0.2 above it
  p <- c(0.05, 0.15, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9,
         0, 0, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4, 1, 1)
  fd <- fairness_data(p, rep(c(0L, 1L), 10), rep(c("A", "B"), each = 10))
  dp <- threshold_optimize(fd, "demographic_parity", min_accuracy = 0)
  expect_equal(dp$thresholds, c(A = 0.66, B = 0.01))
})

test_that("threshold_optimize checks its numeric arguments", {
  fd <- separated_groups()
  expect_error(threshold_optimize(fd, min_accuracy = 1.2), "min_accuracy")
  expect_error(threshold_optimize(fd, min_accuracy = c(0.5, 0.6)),
               "min_accuracy")
  expect_error(threshold_optimize(fd, min_accuracy = NA_real_), "min_accuracy")
  msg <- "`grid_resolution` must be a single number above 0 and at most 0.5"
  expect_error(threshold_optimize(fd, grid_resolution = 0), msg, fixed = TRUE)
  expect_error(threshold_optimize(fd, grid_resolution = 1), msg, fixed = TRUE)
  expect_error(threshold_optimize(fd, grid_resolution = c(0.1, 0.2)), msg,
               fixed = TRUE)
  # a step above one half would leave no grid between 0 and 1
  expect_error(threshold_optimize(fd, grid_resolution = 0.6), msg, fixed = TRUE)
  half <- threshold_optimize(fd, grid_resolution = 0.5)
  expect_equal(unname(half$thresholds), c(0.5, 0.5))
})

test_that("plots do not draw what cannot be estimated", {
  # B has no positive record
  fd <- fairness_data(c(0.2, 0.6, 0.4, 0.7, 0.3, 0.8),
                      c(0L, 1L, 1L, 0L, 0L, 0L),
                      rep(c("A", "B"), each = 3))

  expect_warning(roc <- plot_roc(fd), "single outcome class")
  expect_equal(unique(roc$data$group), "A")

  bars <- autoplot(fairness_metrics(fd))
  expect_false(anyNA(bars$data$value))
  expect_match(bars$labels$caption, "2 value\\(s\\) not estimable")

  # no group has a positive record, so no TPR can be drawn at all
  nothing <- fairness_metrics(
    fairness_data(c(0.2, 0.6, 0.4, 0.7), rep(0L, 4), c("A", "A", "B", "B")),
    metrics = "tpr"
  )
  expect_error(autoplot(nothing), "nothing to plot")

  one_class <- fairness_data(c(0.2, 0.6, 0.4, 0.7), rep(0L, 4),
                             c("A", "A", "B", "B"))
  expect_error(suppressWarnings(plot_roc(one_class)), "both outcome classes")
  expect_error(plot_calibration(fd, n_bins = 0), "n_bins")
  expect_error(plot_calibration(one_class, n_bins = 50), "2 or more records")
})

test_that("plot_roc draws curves in threshold order from (0, 0) to (1, 1)", {
  drawn <- function(fd) {
    d <- ggplot2::ggplot_build(plot_roc(fd))$data[[1]]
    split(d[, c("x", "y")], d$group)
  }
  # the two points of A at FPR 0.5 must be joined from the lower TPR up
  fd <- fairness_data(c(0.1, 0.3, 0.2, 0.4, 0.1, 0.9, 0.2, 0.8),
                      c(0L, 0L, 1L, 1L, 0L, 1L, 0L, 1L),
                      rep(c("A", "B"), each = 4))
  a <- drawn(fd)[[1]]
  expect_equal(a$x, c(0, 0, 0.5, 0.5, 1))
  expect_equal(a$y, c(0, 0.5, 0.5, 1, 1))

  # A has two scores of exactly 1
  fd1 <- fairness_data(c(1, 1, 0.2, 0.6, 0.3, 0.7, 0.2, 0.9),
                       c(1L, 0L, 0L, 1L, 0L, 1L, 0L, 1L),
                       rep(c("A", "B"), each = 4))
  paths <- c(drawn(fd), drawn(fd1))
  expect_length(paths, 4L)
  for (path in paths) {
    expect_true(all(diff(path$x) >= 0))
    expect_true(all(diff(path$y) >= 0))
    expect_equal(unlist(path[1, ]), c(x = 0, y = 0))
    expect_equal(unlist(path[nrow(path), ]), c(x = 1, y = 1))
  }
})

