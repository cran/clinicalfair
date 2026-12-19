# Records with known rates at threshold 0.5. `prev` is the prevalence in each
# group, `tpr` and `fpr` the chance of a score at or above 0.5 among its
# positive and negative records. The selection rate of a group is then
# prev * tpr + (1 - prev) * fpr. Group "A" is the reference.
sim_rates <- function(n, prev, tpr, fpr) {
  k <- length(n)
  total <- sum(n)
  grp <- rep(LETTERS[seq_len(k)], n)
  lab <- stats::rbinom(total, 1, rep(prev, n))
  sel <- stats::rbinom(total, 1, ifelse(lab == 1L, rep(tpr, n), rep(fpr, n)))
  pred <- ifelse(sel == 1L, stats::runif(total, 0.5, 1),
                 stats::runif(total, 0, 0.49))
  fairness_data(pred, lab, grp, reference_group = "A")
}

# The comparison limits computed from scratch: groups are resampled in sorted
# order, replicate b of a group is paired with replicate b of the reference.
paired_limits <- function(fd, n_boot, level) {
  rate <- function(a, b) if (b > 0) a / b else NA_real_
  reps <- lapply(fd$groups, function(g) {
    cls <- fd$predicted_class[fd$protected == g]
    lab <- fd$labels[fd$protected == g]
    vapply(seq_len(n_boot), function(b) {
      i <- sample.int(length(lab), replace = TRUE)
      c(sum(cls[i] == 1L) / length(lab),
        rate(sum(cls[i] == 1L & lab[i] == 1L), sum(lab[i] == 1L)))
    }, numeric(2))
  })
  names(reps) <- fd$groups
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  rows <- list()
  for (g in setdiff(fd$groups, fd$reference_group)) {
    for (m in 1:2) {
      v <- reps[[g]][m, ]
      r <- reps[[fd$reference_group]][m, ]
      both <- !is.na(v) & !is.na(r)
      d <- (v - r)[both]
      ratio <- ifelse(r[both] > 0, v[both] / r[both],
                      ifelse(v[both] > 0, Inf, NA_real_))
      ratio <- ratio[!is.na(ratio)]
      rows <- c(rows, list(data.frame(
        group = g, metric = c("selection_rate", "tpr")[m],
        ratio_lower = stats::quantile(ratio, probs[1], names = FALSE),
        ratio_upper = stats::quantile(ratio, probs[2], names = FALSE),
        difference_lower = stats::quantile(d, probs[1], names = FALSE),
        difference_upper = stats::quantile(d, probs[2], names = FALSE),
        n_boot_ratio = length(ratio), n_boot_difference = length(d)
      )))
    }
  }
  do.call(rbind, rows)
}

limit_cols <- c("ratio_lower", "ratio_upper", "difference_lower",
                "difference_upper")

test_that("comparison limits follow the replicate rules on a hand example", {
  # five replicates of one metric in a group and in the reference group
  value <- c(0.2, 0.45, NA, 0.5, 0)
  ref   <- c(0.4, 0.5, 0.3, 0, 0)
  res <- .comparison_limits(matrix(value, nrow = 1), matrix(ref, nrow = 1),
                            level = 0.5)
  # ratios: 0.5 and 0.9, Inf for 0.5 / 0; replicate 3 has no value and
  # replicate 5 is 0 / 0. Type 7 quartiles of (0.5, 0.9, Inf): the lower
  # one is halfway between 0.5 and 0.9.
  expect_identical(res$n_ratio, 3L)
  expect_equal(res$ratio_lower, 0.7)
  expect_identical(res$ratio_upper, Inf)
  # differences: -0.2, -0.05, 0.5 and 0; quartiles of (-0.2, -0.05, 0, 0.5)
  # are -0.2 + 0.75 * 0.15 and 0 + 0.25 * 0.5
  expect_identical(res$n_difference, 4L)
  expect_equal(res$difference_lower, -0.0875)
  expect_equal(res$difference_upper, 0.125)
})

test_that("each metric is compared with its own row of the reference", {
  # nine replicates; the 10% and 90% points of nine sorted values are at
  # positions 1.8 and 8.2
  value <- rbind(seq(0.1, 0.9, by = 0.1), rep(0.5, 9))
  ref   <- rbind(rep(0.5, 9), seq(0.1, 0.9, by = 0.1))
  res <- .comparison_limits(value, ref, level = 0.8)
  expect_identical(res$n_ratio, c(9L, 9L))
  expect_identical(res$n_difference, c(9L, 9L))
  # row 1: ratios 0.2, 0.4, ..., 1.8 and differences -0.4, ..., 0.4
  expect_equal(res$ratio_lower[1], 0.36)
  expect_equal(res$ratio_upper[1], 1.64)
  expect_equal(res$difference_lower[1], -0.32)
  expect_equal(res$difference_upper[1], 0.32)
  # row 2: ratios 0.5 / 0.9, ..., 0.5 / 0.1 and the differences reversed
  ratio <- sort(0.5 / seq(0.1, 0.9, by = 0.1))
  expect_equal(res$ratio_lower[2], ratio[1] + 0.8 * (ratio[2] - ratio[1]))
  expect_equal(res$ratio_upper[2], ratio[8] + 0.2 * (ratio[9] - ratio[8]))
  expect_equal(res$difference_lower[2], -0.32)
  expect_equal(res$difference_upper[2], 0.32)
})

test_that("a comparison without usable replicates has no limits", {
  res <- .comparison_limits(matrix(c(NA, 0.2, 0), nrow = 1),
                            matrix(c(0.3, NA, 0), nrow = 1), level = 0.9)
  # only the third pair has two values, and it is 0 / 0
  expect_identical(res$n_ratio, 0L)
  expect_identical(res$n_difference, 1L)
  expect_true(is.na(res$ratio_lower))
  expect_true(is.na(res$ratio_upper))
  expect_equal(c(res$difference_lower, res$difference_upper), c(0, 0))
})

test_that("a limit between -Inf and Inf is unbounded on its own side", {
  # two pairs whose reference value is not positive, as net benefit can
  # have. Such a pair has a ratio of Inf with the sign of the group's
  # value: Inf for 0.1 against 0, -Inf for -0.1 against -0.2. A quartile
  # of (-Inf, Inf) interpolates between the two, which is NaN.
  expect_true(all(is.nan(stats::quantile(c(-Inf, Inf), c(0.25, 0.75),
                                         names = FALSE))))
  res <- .comparison_limits(matrix(c(0.1, -0.1), nrow = 1),
                            matrix(c(0, -0.2), nrow = 1), level = 0.5)
  expect_identical(res$n_ratio, 2L)
  expect_identical(res$ratio_lower, -Inf)
  expect_identical(res$ratio_upper, Inf)
  # both differences are 0.1
  expect_identical(res$n_difference, 2L)
  expect_equal(c(res$difference_lower, res$difference_upper), c(0.1, 0.1))
})

test_that("ci = TRUE adds limits for ratio and difference", {
  withr::local_seed(42)
  fd <- sim_rates(c(120, 90, 60), prev = c(0.4, 0.3, 0.5),
                  tpr = c(0.8, 0.6, 0.7), fpr = c(0.3, 0.2, 0.25))
  fm <- fairness_metrics(fd, ci = TRUE, n_boot = 200, seed = 3)

  # the columns present before keep their places, n_boot stays last
  expect_identical(names(fm), c(
    "group", "metric", "value", "ci_lower", "ci_upper", "ratio",
    "difference", "n", "status", "reason", "ci_reason", limit_cols,
    "n_boot_ratio", "n_boot_difference", "n_boot"
  ))
  expect_true(all(is.na(fm$ci_reason)))
  ref <- fm[fm$group == "A", ]
  expect_equal(ref$ratio, rep(1, 7))
  expect_equal(ref$difference, rep(0, 7))
  for (col in limit_cols) expect_true(all(is.na(ref[[col]])))
  expect_true(all(is.na(ref$n_boot_ratio)))
  expect_true(all(is.na(ref$n_boot_difference)))

  other <- fm[fm$group != "A", ]
  expect_false(anyNA(other[limit_cols]))
  expect_true(all(other$ratio_lower <= other$ratio_upper))
  expect_true(all(other$difference_lower <= other$difference_upper))
  expect_identical(other$n_boot_ratio, rep(200L, 14))
  expect_identical(other$n_boot_difference, rep(200L, 14))
  expect_type(fm$n_boot_ratio, "integer")

  # ci = FALSE has none of this
  plain <- fairness_metrics(fd)
  expect_false(any(c(limit_cols, "n_boot_ratio", "n_boot_difference") %in%
                     names(plain)))
  expect_null(attr(plain, "comparison_level"))
})

test_that("the limits equal a paired bootstrap computed from scratch", {
  withr::local_seed(7)
  fd <- sim_rates(c(80, 60, 40), prev = c(0.4, 0.3, 0.5),
                  tpr = c(0.8, 0.6, 0.7), fpr = c(0.3, 0.2, 0.25))
  fm <- fairness_metrics(fd, metrics = c("selection_rate", "tpr"), ci = TRUE,
                         n_boot = 150, ci_level = 0.9, seed = 11)
  withr::local_seed(11)
  expected <- paired_limits(fd, n_boot = 150, level = 0.9)

  other <- as.data.frame(fm[fm$group != "A", ])
  expect_identical(other$group, expected$group)
  expect_identical(other$metric, expected$metric)
  for (col in limit_cols) {
    expect_equal(other[[col]], expected[[col]], tolerance = 1e-12)
  }
  expect_identical(other$n_boot_ratio, expected$n_boot_ratio)
  expect_identical(other$n_boot_difference, expected$n_boot_difference)
})

test_that("another reference group changes the comparisons, not the draws", {
  withr::local_seed(7)
  d <- sim_rates(c(80, 60, 40), prev = c(0.4, 0.3, 0.5),
                 tpr = c(0.8, 0.6, 0.7), fpr = c(0.3, 0.2, 0.25))
  fd_c <- fairness_data(d$predictions, d$labels, d$protected,
                        reference_group = "C")
  fm_a <- fairness_metrics(d, metrics = c("selection_rate", "tpr"),
                           ci = TRUE, n_boot = 150, seed = 11)
  fm_c <- fairness_metrics(fd_c, metrics = c("selection_rate", "tpr"),
                           ci = TRUE, n_boot = 150, seed = 11)
  for (col in c("value", "ci_lower", "ci_upper", "n_boot")) {
    expect_identical(fm_a[[col]], fm_c[[col]])
  }
  # A against C is the mirror image of C against A
  a_c <- fm_c[fm_c$group == "A", ]
  c_a <- fm_a[fm_a$group == "C", ]
  expect_equal(a_c$difference_lower, -c_a$difference_upper)
  expect_equal(a_c$difference_upper, -c_a$difference_lower)
  # for the ratio only nearly: a percentile is interpolated between two
  # replicates, and the reciprocal of that is not the interpolated reciprocal
  expect_equal(a_c$ratio_lower, 1 / c_a$ratio_upper, tolerance = 1e-3)
  expect_equal(a_c$ratio_upper, 1 / c_a$ratio_lower, tolerance = 1e-3)
})

test_that("95% comparison intervals cover the truth at the nominal rate", {
  skip_on_cran()
  # 400 data sets per design, 400 replicates each, groups of 200 to 300
  # records. If an interval covers with probability 0.95, the number of
  # data sets in which it does is Binomial(400, 0.95). Each count has to
  # lie in the central 99.8% of that distribution, 365 to 392 (0.9125 to
  # 0.98). The intervals of a design come from the same data sets and are
  # correlated; selection rate and TPR are nearly independent, so the mean
  # coverage of a design has a standard deviation of at most
  # sqrt(0.95 * 0.05 / 800) = 0.0077. It has to lie between 0.92 and 0.98,
  # four of these below and above 0.95. A 90% interval has an expected mean
  # of 0.90 and fails; a 99% interval fails the upper limit of the counts.
  # (With 2000 data sets per design the coverage was 0.936 to 0.953.)
  n_sim <- 400
  accept <- stats::qbinom(c(0.001, 0.999), n_sim, 0.95)
  expect_identical(accept, c(365, 392))
  mean_ok <- function(counts) {
    m <- mean(counts) / n_sim
    m >= 0.92 && m <= 0.98
  }

  coverage <- function(n, prev, tpr, fpr) {
    sr <- prev * tpr + (1 - prev) * fpr
    truth <- data.frame(
      group = rep(LETTERS[seq_along(n)[-1]], each = 2),
      metric = c("selection_rate", "tpr"),
      ratio = as.vector(rbind(sr[-1] / sr[1], tpr[-1] / tpr[1])),
      difference = as.vector(rbind(sr[-1] - sr[1], tpr[-1] - tpr[1]))
    )
    hits <- matrix(0L, nrow(truth), 2,
                   dimnames = list(NULL, c("ratio", "difference")))
    for (s in seq_len(n_sim)) {
      fm <- fairness_metrics(sim_rates(n, prev, tpr, fpr),
                             metrics = c("selection_rate", "tpr"),
                             ci = TRUE, n_boot = 400)
      fm <- fm[fm$group != "A", ]
      stopifnot(identical(fm$group, truth$group),
                identical(fm$metric, truth$metric))
      hits[, "ratio"] <- hits[, "ratio"] +
        (fm$ratio_lower <= truth$ratio & truth$ratio <= fm$ratio_upper)
      hits[, "difference"] <- hits[, "difference"] +
        (fm$difference_lower <= truth$difference &
           truth$difference <= fm$difference_upper)
    }
    cbind(truth[c("group", "metric")], hits)
  }

  withr::local_seed(2026)
  two <- coverage(c(300, 200), prev = c(0.4, 0.3), tpr = c(0.8, 0.65),
                  fpr = c(0.25, 0.15))
  # the two quantities named in the design: TPR difference, selection ratio
  expect_true(two$difference[two$metric == "tpr"] >= accept[1] &&
                two$difference[two$metric == "tpr"] <= accept[2])
  expect_true(two$ratio[two$metric == "selection_rate"] >= accept[1] &&
                two$ratio[two$metric == "selection_rate"] <= accept[2])
  counts_two <- unlist(two[c("ratio", "difference")])
  expect_true(all(counts_two >= accept[1] & counts_two <= accept[2]))
  expect_true(mean_ok(counts_two))

  withr::local_seed(2027)
  three <- coverage(c(300, 250, 200), prev = c(0.4, 0.3, 0.35),
                    tpr = c(0.8, 0.65, 0.8), fpr = c(0.25, 0.15, 0.3))
  counts_three <- unlist(three[c("ratio", "difference")])
  expect_true(all(counts_three >= accept[1] & counts_three <= accept[2]))
  expect_true(mean_ok(counts_three))
})

test_that("in large groups the limits agree with the Wald and Katz intervals", {
  skip_on_cran()
  # 4000 records per group and 4000 replicates. A percentile limit at 2.5%
  # from B normal replicates has a Monte Carlo standard error of
  # sqrt(0.025 * 0.975 / B) / dnorm(1.96) = 0.042 standard errors of the
  # estimate for B = 4000; 0.15 standard errors allows for that (3.5 times)
  # and for the skewness of the estimate, of order 1 / sqrt(4000).
  withr::local_seed(31)
  n <- 4000
  fd <- sim_rates(c(n, n), prev = c(0.4, 0.4), tpr = c(0.7, 0.5),
                  fpr = c(0.3, 0.2))
  fm <- fairness_metrics(fd, metrics = "selection_rate", ci = TRUE,
                         n_boot = 4000, seed = 1)
  p0 <- fm$value[fm$group == "A"]
  p1 <- fm$value[fm$group == "B"]
  b <- fm[fm$group == "B", ]
  z <- stats::qnorm(0.975)

  se_diff <- sqrt(p1 * (1 - p1) / n + p0 * (1 - p0) / n)
  wald <- (p1 - p0) + c(-1, 1) * z * se_diff
  expect_lt(abs(b$difference_lower - wald[1]), 0.15 * se_diff)
  expect_lt(abs(b$difference_upper - wald[2]), 0.15 * se_diff)

  # Katz et al. (1978): Wald limits for the log of a ratio of proportions
  se_log <- sqrt((1 - p1) / (n * p1) + (1 - p0) / (n * p0))
  katz <- log(p1 / p0) + c(-1, 1) * z * se_log
  expect_lt(abs(log(b$ratio_lower) - katz[1]), 0.15 * se_log)
  expect_lt(abs(log(b$ratio_upper) - katz[2]), 0.15 * se_log)
})

test_that("replicates with a reference value of zero give an infinite ratio", {
  # the reference group A has one false positive among 12 negatives, so about
  # a third of its replicates have an FPR of zero; B has an FPR of one half
  p <- c(0.9, rep(0.1, 11), rep(0.9, 8), rep(c(0.9, 0.1), 10), rep(0.9, 8))
  y <- c(rep(0L, 12), rep(1L, 8), rep(0L, 20), rep(1L, 8))
  g <- rep(c("A", "B"), c(20, 28))
  fd <- fairness_data(p, y, g, reference_group = "A")
  fm <- fairness_metrics(fd, metrics = "fpr", ci = TRUE, n_boot = 400,
                         seed = 5)
  b <- fm[fm$group == "B", ]
  expect_equal(b$ratio, 0.5 / (1 / 12))
  expect_identical(b$ratio_upper, Inf)
  expect_true(is.finite(b$ratio_lower))
  expect_gt(b$ratio_lower, 1)
  # the difference needs no positive reference value
  expect_true(is.finite(b$difference_lower) && is.finite(b$difference_upper))
  expect_identical(b$n_boot_difference, 400L)
  # B always has false positives here, so no pair is 0 / 0
  expect_identical(b$n_boot_ratio, 400L)
})

test_that("a ratio that is NA has no limits", {
  # the reference group A has no false positive at all: its FPR is zero in
  # the data and in every replicate
  p <- c(rep(0.1, 12), rep(0.9, 8), rep(c(0.9, 0.1), 10), rep(0.9, 8))
  y <- c(rep(0L, 12), rep(1L, 8), rep(0L, 20), rep(1L, 8))
  g <- rep(c("A", "B"), c(20, 28))
  fd <- fairness_data(p, y, g, reference_group = "A")
  fm <- fairness_metrics(fd, metrics = c("fpr", "tpr"), ci = TRUE,
                         n_boot = 200, seed = 5)
  b <- fm[fm$group == "B" & fm$metric == "fpr", ]
  expect_true(is.na(b$ratio))
  expect_true(is.na(b$ratio_lower))
  expect_true(is.na(b$ratio_upper))
  expect_identical(b$n_boot_ratio, 0L)
  # the difference is 0.5 - 0; A's FPR is 0 in every replicate, so its
  # limits would leave out A's sampling error and are left out as well
  expect_equal(b$difference, 0.5)
  expect_true(is.na(b$difference_lower) && is.na(b$difference_upper))
  expect_identical(b$n_boot_difference, 0L)
  expect_identical(b$ci_reason,
                   "bootstrap replicates do not vary in the reference group")
  a <- fm[fm$group == "A" & fm$metric == "fpr", ]
  expect_true(is.na(a$ci_lower) && is.na(a$ci_upper))
  expect_identical(a$ci_reason,
                   "bootstrap replicates do not vary in this group")

  # a metric that is not estimable in the group: nothing to compare
  fd2 <- fairness_data(c(0.2, 0.6, 0.4, 0.7, 0.3, 0.8),
                       c(0L, 1L, 1L, 0L, 0L, 0L),
                       rep(c("A", "B"), each = 3), reference_group = "A")
  fm2 <- fairness_metrics(fd2, metrics = "tpr", ci = TRUE, n_boot = 50,
                          seed = 1)
  b2 <- fm2[fm2$group == "B", ]
  for (col in limit_cols) expect_true(is.na(b2[[col]]))
  expect_identical(b2$n_boot_ratio, 0L)
  expect_identical(b2$n_boot_difference, 0L)
})

test_that("seed fixes the result and leaves the caller's random state alone", {
  withr::local_seed(1)
  fd <- sim_rates(c(60, 50), prev = c(0.4, 0.3), tpr = c(0.8, 0.6),
                  fpr = c(0.3, 0.2))

  withr::local_seed(100)
  before <- .Random.seed
  fm1 <- fairness_metrics(fd, ci = TRUE, n_boot = 100, seed = 99)
  expect_identical(.Random.seed, before)
  next_draw <- stats::runif(1)

  withr::local_seed(555)
  fm2 <- fairness_metrics(fd, ci = TRUE, n_boot = 100, seed = 99)
  expect_identical(fm1, fm2)
  # the stream continues as if fairness_metrics() had not been called
  withr::local_seed(100)
  expect_identical(stats::runif(1), next_draw)

  # another seed gives other limits
  fm3 <- fairness_metrics(fd, ci = TRUE, n_boot = 100, seed = 98)
  expect_false(identical(fm1$ci_lower, fm3$ci_lower))

  # seed = 99 gives what set.seed(99) gives with R's default generators
  withr::local_seed(99)
  fm4 <- fairness_metrics(fd, ci = TRUE, n_boot = 100)
  expect_identical(as.data.frame(fm1), as.data.frame(fm4))

  # without a seed the caller's stream is used and moves on
  withr::local_seed(100)
  fairness_metrics(fd, ci = TRUE, n_boot = 100)
  expect_false(identical(.Random.seed, before))
})

test_that("seed does not depend on the caller's kind of generator", {
  withr::local_seed(1)
  fd <- sim_rates(c(60, 50), prev = c(0.4, 0.3), tpr = c(0.8, 0.6),
                  fpr = c(0.3, 0.2))
  fm1 <- fairness_metrics(fd, ci = TRUE, n_boot = 60, seed = 4)
  withr::local_preserve_seed()
  suppressWarnings(RNGkind("Wichmann-Hill", "Box-Muller", "Rounding"))
  withr::local_seed(12)
  kinds <- RNGkind()
  before <- .Random.seed
  fm2 <- fairness_metrics(fd, ci = TRUE, n_boot = 60, seed = 4)
  expect_identical(fm1, fm2)
  expect_identical(RNGkind(), kinds)
  expect_identical(.Random.seed, before)
})

test_that("a session without a random number state is left without one", {
  withr::local_seed(1)
  fd <- sim_rates(c(60, 50), prev = c(0.4, 0.3), tpr = c(0.8, 0.6),
                  fpr = c(0.3, 0.2))
  withr::local_preserve_seed()
  rm(".Random.seed", envir = globalenv())
  fairness_metrics(fd, ci = TRUE, n_boot = 20, seed = 4)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("the random number state is restored when the call fails", {
  withr::local_seed(1)
  fd <- sim_rates(c(60, 50), prev = c(0.4, 0.3), tpr = c(0.8, 0.6),
                  fpr = c(0.3, 0.2))
  # scores turned into text make the Brier score fail after the seed is set
  broken <- fd
  broken$predictions <- as.character(fd$predictions)
  withr::local_seed(100)
  before <- .Random.seed
  expect_error(fairness_metrics(broken, metrics = "brier", ci = TRUE,
                                n_boot = 20, seed = 3))
  expect_identical(.Random.seed, before)
  # the same call with the intact object does set the seed
  expect_no_error(fairness_metrics(fd, metrics = "brier", ci = TRUE,
                                   n_boot = 20, seed = 3))
  expect_identical(.Random.seed, before)
})

test_that("seed is checked", {
  withr::local_seed(1)
  fd <- fairness_data(runif(40), rbinom(40, 1, 0.5), rep(c("A", "B"), 20))
  expect_error(fairness_metrics(fd, ci = TRUE, n_boot = 20, seed = "a"),
               "seed")
  expect_error(fairness_metrics(fd, ci = TRUE, n_boot = 20, seed = c(1, 2)),
               "seed")
  expect_error(fairness_metrics(fd, ci = TRUE, n_boot = 20, seed = 1.5),
               "seed")
  expect_error(fairness_metrics(fd, ci = TRUE, n_boot = 20, seed = NA_real_),
               "seed")
  expect_error(fairness_metrics(fd, ci = TRUE, n_boot = 20, adjust = "holm"),
               "adjust")
})

test_that("per-group intervals are as computed before replicates were kept", {
  # values of ci_lower and ci_upper obtained with the previous code for
  # set.seed(7), 300 replicates and the bundled data
  data(compas_sim, package = "clinicalfair")
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  withr::local_seed(7)
  fm <- fairness_metrics(fd, ci = TRUE, n_boot = 300)
  expect_equal(fm$ci_lower, c(
    0.52796052631578949, 0.86303488529596484, 0.23052447552447553,
    0.69780399645365887, 0.77960526315789469, 0.14158044923108554,
    0.87783768323283595, 0.24489795918367346, 0.50528846153846152,
    0.035316361935207208, 0.79546303211351754, 0.73335459183673468,
    0.14115655694642859, 0.85665691592308579
  ), tolerance = 1e-12)
  expect_equal(fm$ci_upper, c(
    0.61184210526315785, 0.93419940777119748, 0.31918298192771083,
    0.79084862084541518, 0.83889802631578947, 0.1615360505279605,
    0.92145048873553437, 0.33163265306122447, 0.64221099887766553,
    0.10813465089381732, 0.92274509803921556, 0.81511479591836733,
    0.16964382904336733, 0.91993588258637349
  ), tolerance = 1e-12)
  expect_identical(fm$n_boot, rep(300L, 14))

  # three groups, a 90% level and a named reference group
  withr::local_seed(101)
  n <- 450
  p3 <- round(runif(n), 2)
  y3 <- rbinom(n, 1, p3)
  g3 <- sample(c("A", "B", "C"), n, replace = TRUE, prob = c(0.5, 0.3, 0.2))
  fd3 <- fairness_data(p3, y3, g3, threshold = 0.4, reference_group = "B")
  withr::local_seed(8)
  fm3 <- fairness_metrics(fd3, ci = TRUE, n_boot = 250, ci_level = 0.9)
  expect_equal(fm3$ci_lower, c(
    0.5535714285714286, 0.81220619658119664, 0.28240320629159105,
    0.65166666666666662, 0.70736607142857144, 0.15005899553571428,
    0.77683840447309205, 0.6032142857142857, 0.86668544072092368,
    0.32346695557963168, 0.59319575773064148, 0.68892857142857133,
    0.12923407142857141, 0.80878744194051799, 0.5, 0.73446540880503142,
    0.1410299003322259, 0.70408249158249159, 0.70930232558139539,
    0.1056831395348837, 0.82288157692897679
  ), tolerance = 1e-12)
  expect_equal(fm3$ci_upper, c(
    0.6607142857142857, 0.92084109972040995, 0.4314387131560028,
    0.76985754985754995, 0.8035714285714286, 0.19550319196428573,
    0.86496268351840655, 0.72857142857142854, 0.97207436399217217,
    0.51425438596491224, 0.75845017051913599, 0.80714285714285716,
    0.17934807142857143, 0.91148607272305981, 0.66279069767441856,
    0.91760204081632646, 0.38669296987087509, 0.89379528985507239,
    0.8668604651162789, 0.17372709302325581, 0.94250965250965246
  ), tolerance = 1e-12)
})

test_that("bonferroni widens the comparison limits only", {
  withr::local_seed(42)
  fd <- sim_rates(c(120, 90, 60), prev = c(0.4, 0.3, 0.5),
                  tpr = c(0.8, 0.6, 0.7), fpr = c(0.3, 0.2, 0.25))
  metrics <- c("selection_rate", "tpr", "fpr")
  plain <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                            seed = 2)
  expect_identical(attr(plain, "adjust"), "none")
  expect_identical(attr(plain, "n_comparisons"), 6L)
  expect_identical(attr(plain, "ci_level"), 0.95)
  expect_identical(attr(plain, "comparison_level"), 0.95)

  # two groups besides the reference and three metrics, each comparison
  # with a ratio: m = 6
  expect_message(
    adj <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                            adjust = "bonferroni", seed = 2),
    "n_boot"
  )
  expect_identical(attr(adj, "adjust"), "bonferroni")
  expect_identical(attr(adj, "n_comparisons"), 6L)
  expect_identical(attr(adj, "ci_level"), 0.95)
  expect_equal(attr(adj, "comparison_level"), 1 - 0.05 / 6)

  # the per-group intervals keep ci_level
  for (col in c("value", "ci_lower", "ci_upper", "ratio", "difference",
                "n_boot", "n_boot_ratio", "n_boot_difference")) {
    expect_identical(adj[[col]], plain[[col]])
  }
  # the comparison limits are those of the level 1 - 0.05 / 6 ...
  direct <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                             ci_level = 1 - 0.05 / 6, seed = 2)
  for (col in limit_cols) expect_identical(adj[[col]], direct[[col]])
  # ... and enclose the unadjusted ones
  other <- adj$group != "A"
  expect_true(all(adj$ratio_lower[other] <= plain$ratio_lower[other]))
  expect_true(all(adj$ratio_upper[other] >= plain$ratio_upper[other]))
  expect_true(any(adj$difference_lower[other] < plain$difference_lower[other]))
  expect_true(any(adj$difference_upper[other] > plain$difference_upper[other]))

  expect_match(cli::cli_fmt(capture.output(print(adj))), "Bonferroni",
               all = FALSE)
})

test_that("the message on n_boot follows the 25-replicate rule", {
  withr::local_seed(42)
  fd <- sim_rates(c(60, 50), prev = c(0.4, 0.3), tpr = c(0.8, 0.6),
                  fpr = c(0.3, 0.2))
  # one comparison: the level stays 0.95 and 25 replicates beyond a limit
  # need n_boot = 25 / 0.025 = 1000
  expect_message(
    fairness_metrics(fd, metrics = "selection_rate", ci = TRUE, n_boot = 999,
                     adjust = "bonferroni", seed = 1),
    "1000"
  )
  expect_no_message(
    fairness_metrics(fd, metrics = "selection_rate", ci = TRUE, n_boot = 1000,
                     adjust = "bonferroni", seed = 1)
  )
  # two comparisons: level 0.975, 25 / 0.0125 = 2000
  expect_message(
    fairness_metrics(fd, metrics = c("selection_rate", "accuracy"), ci = TRUE,
                     n_boot = 1999, adjust = "bonferroni", seed = 1),
    "2000"
  )
  expect_no_message(
    fairness_metrics(fd, metrics = c("selection_rate", "accuracy"), ci = TRUE,
                     n_boot = 2000, adjust = "bonferroni", seed = 1)
  )
  # without the adjustment nothing is said, as before
  expect_no_message(
    fairness_metrics(fd, metrics = "selection_rate", ci = TRUE, n_boot = 50,
                     seed = 1)
  )
})

test_that("bonferroni counts the comparisons with a ratio or a difference", {
  # the reference group A has no false positive, so B and C have an FPR
  # difference but no FPR ratio: two groups and three metrics give six
  # comparisons. A's FPR is 0 in every replicate, so the limits of the two
  # FPR comparisons are then left out, after they have been counted.
  withr::local_seed(42)
  fd <- sim_rates(c(120, 90, 60), prev = c(0.4, 0.3, 0.5),
                  tpr = c(0.8, 0.6, 0.7), fpr = c(0, 0.2, 0.25))
  metrics <- c("selection_rate", "tpr", "fpr")
  adj <- suppressMessages(
    fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                     adjust = "bonferroni", seed = 2)
  )
  other <- adj$group != "A"
  expect_identical(is.na(adj$ratio[other]), rep(c(FALSE, FALSE, TRUE), 2))
  expect_false(anyNA(adj$difference[other]))
  expect_identical(attr(adj, "n_comparisons"), 6L)
  expect_equal(attr(adj, "comparison_level"), 1 - 0.05 / 6)
  direct <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                             ci_level = 1 - 0.05 / 6, seed = 2)
  for (col in limit_cols) expect_identical(adj[[col]], direct[[col]])
  expect_match(cli::cli_fmt(capture.output(print(adj))),
               "Bonferroni, 6 comparisons", all = FALSE)
})

test_that("bonferroni counts net benefit compared by its difference only", {
  # A, the reference, selects many more negative records than positive
  # ones, so its net benefit at the threshold of 0.5 is below zero and B
  # and C have no net-benefit ratio. Their differences still get limits:
  # with the TPR that makes four sets of limits, so m is 4.
  withr::local_seed(5)
  fd <- sim_rates(c(150, 120, 100), prev = c(0.2, 0.4, 0.5),
                  tpr = c(0.8, 0.7, 0.75), fpr = c(0.7, 0.2, 0.25))
  metrics <- c("tpr", "net_benefit")
  adj <- suppressMessages(
    fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                     adjust = "bonferroni", seed = 3)
  )
  nb <- adj[adj$metric == "net_benefit", ]
  expect_lt(nb$value[nb$group == "A"], 0)
  other <- nb$group != "A"
  expect_true(all(is.na(nb$ratio[other])))
  expect_false(anyNA(c(nb$difference_lower[other],
                       nb$difference_upper[other])))
  expect_identical(attr(adj, "n_comparisons"), 4L)
  expect_equal(attr(adj, "comparison_level"), 1 - 0.05 / 4)
  direct <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                             ci_level = 1 - 0.05 / 4, seed = 3)
  for (col in limit_cols) expect_identical(adj[[col]], direct[[col]])
})

test_that("bonferroni with nothing to adjust gives no message on n_boot", {
  # A, the reference, has no positive record, so no TPR comparison has a
  # ratio or a difference: m is 0, the level stays 0.95, and there is no
  # Bonferroni level to speak of
  withr::local_seed(42)
  fd <- sim_rates(c(120, 90, 60), prev = c(0, 0.3, 0.5),
                  tpr = c(0.8, 0.6, 0.7), fpr = c(0.1, 0.2, 0.25))
  expect_no_message(
    none <- fairness_metrics(fd, metrics = "tpr", ci = TRUE, n_boot = 300,
                             adjust = "bonferroni", seed = 2)
  )
  expect_true(all(is.na(none$difference[none$group != "A"])))
  expect_identical(attr(none, "n_comparisons"), 0L)
  expect_identical(attr(none, "comparison_level"), 0.95)
  # with two comparisons to adjust for, the same n_boot gets the message
  expect_message(
    fairness_metrics(fd, metrics = "selection_rate", ci = TRUE,
                     n_boot = 300, adjust = "bonferroni", seed = 2),
    "Bonferroni level 0.975"
  )
})

test_that("an interval of zero width is left out, with the reason", {
  # A: 60 records with a TPR and an FPR of one half. B: 5 positive records,
  # all selected, and 7 negative ones, none selected, so its TPR is 1 and
  # its FPR is 0 in every replicate.
  p <- c(rep(c(0.9, 0.1), 30), rep(0.9, 5), rep(0.1, 7))
  y <- c(rep(c(1L, 1L, 0L, 0L), 15), rep(1L, 5), rep(0L, 7))
  g <- rep(c("A", "B"), c(60, 12))
  metrics <- c("selection_rate", "tpr", "fpr")
  flat <- "bootstrap replicates do not vary in this group"
  fm <- fairness_metrics(fairness_data(p, y, g, reference_group = "A"),
                         metrics = metrics, ci = TRUE, n_boot = 300, seed = 2)
  expect_identical(names(fm)[10:11], c("reason", "ci_reason"))

  b <- fm[fm$group == "B", ]
  # the values are estimable; their replicates are all 1 and all 0
  expect_identical(b$status, rep("ok", 3))
  expect_equal(b$value[2:3], c(1, 0))
  expect_identical(b$n_boot, rep(300L, 3))
  expect_true(all(is.na(b$ci_lower[2:3]) & is.na(b$ci_upper[2:3])))
  expect_identical(b$ci_reason, c(NA, flat, flat))
  # the selection rate of 5 / 12 varies and keeps its interval
  expect_lt(b$ci_lower[1], b$ci_upper[1])
  # nor do the comparisons with B's TPR and FPR have limits
  for (col in limit_cols) {
    expect_false(is.na(b[[col]][1]))
    expect_true(all(is.na(b[[col]][2:3])))
  }
  expect_identical(b$n_boot_ratio, c(300L, 0L, 0L))
  expect_identical(b$n_boot_difference, c(300L, 0L, 0L))
  a <- fm[fm$group == "A", ]
  expect_false(anyNA(a$ci_lower))
  expect_true(all(is.na(a$ci_reason)))
  # printing says so
  expect_match(cli::cli_fmt(capture.output(print(fm))),
               "2 rows with limits left out, see ci_reason", all = FALSE)

  # with B as the reference, A keeps its own intervals but not the limits
  # of its comparisons with B's TPR and FPR
  fm_b <- fairness_metrics(fairness_data(p, y, g, reference_group = "B"),
                           metrics = metrics, ci = TRUE, n_boot = 300,
                           seed = 2)
  a_b <- fm_b[fm_b$group == "A", ]
  expect_false(anyNA(a_b$ci_lower))
  expect_identical(a_b$ci_reason, c(
    NA, rep("bootstrap replicates do not vary in the reference group", 2)
  ))
  expect_false(is.na(a_b$difference_lower[1]))
  expect_true(all(is.na(a_b$difference_lower[2:3])))
  expect_identical(fm_b$ci_reason[fm_b$group == "B"], c(NA, flat, flat))
})

test_that("replicates that vary in neither group are said to", {
  # A, the reference, and B select every positive record, so their TPR is
  # 1 in every replicate; B selects no negative record either
  p <- c(rep(0.9, 10), rep(c(0.9, 0.1), 10), rep(0.9, 5), rep(0.1, 7))
  y <- c(rep(1L, 10), rep(0L, 20), rep(1L, 5), rep(0L, 7))
  g <- rep(c("A", "B"), c(30, 12))
  fm <- fairness_metrics(fairness_data(p, y, g, reference_group = "A"),
                         metrics = c("selection_rate", "tpr", "fpr"),
                         ci = TRUE, n_boot = 200, seed = 4)
  expect_identical(fm$ci_reason, c(
    NA, "bootstrap replicates do not vary in this group", NA,
    NA, "bootstrap replicates do not vary in either group",
    "bootstrap replicates do not vary in this group"
  ))
  b_tpr <- fm[fm$group == "B" & fm$metric == "tpr", ]
  expect_equal(b_tpr$ratio, 1)
  expect_true(is.na(b_tpr$ratio_lower) && is.na(b_tpr$ratio_upper))
})

test_that("the bonferroni m counts comparisons whose limits are left out", {
  # B's TPR and FPR do not vary over the replicates, so the limits of
  # their comparisons are left out. They are counted in m all the same,
  # which is 3, and the selection rate gets its limits at that level.
  p <- c(rep(c(0.9, 0.1), 30), rep(0.9, 5), rep(0.1, 7))
  y <- c(rep(c(1L, 1L, 0L, 0L), 15), rep(1L, 5), rep(0L, 7))
  g <- rep(c("A", "B"), c(60, 12))
  fd <- fairness_data(p, y, g, reference_group = "A")
  metrics <- c("selection_rate", "tpr", "fpr")
  adj <- suppressMessages(
    fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                     adjust = "bonferroni", seed = 2)
  )
  b <- adj[adj$group == "B", ]
  expect_true(all(is.na(c(b$ratio_lower[2:3], b$difference_lower[2:3]))))
  expect_false(is.na(b$ratio_lower[1]))
  expect_identical(attr(adj, "n_comparisons"), 3L)
  expect_equal(attr(adj, "comparison_level"), 1 - 0.05 / 3)
  direct <- fairness_metrics(fd, metrics = metrics, ci = TRUE, n_boot = 300,
                             ci_level = 1 - 0.05 / 3, seed = 2)
  for (col in limit_cols) expect_identical(adj[[col]], direct[[col]])
})

test_that("a metric that cannot be estimated is not said not to vary", {
  # A, the reference, selects all 10 of its positive records, so its TPR
  # is 1 in every replicate. B has no positive record, so its TPR cannot
  # be estimated in any replicate: the comparison has no limits for that
  # reason, and ci_reason does not put it down to A's replicates.
  p <- c(rep(0.9, 10), rep(c(0.9, 0.1), 10), rep(c(0.9, 0.1), 6))
  y <- c(rep(1L, 10), rep(0L, 20), rep(0L, 12))
  g <- rep(c("A", "B"), c(30, 12))
  fm <- fairness_metrics(fairness_data(p, y, g, reference_group = "A"),
                         metrics = c("tpr", "fpr"), ci = TRUE, n_boot = 200,
                         seed = 4)
  b <- fm[fm$group == "B", ]
  expect_identical(b$status, c("not_estimable", "ok"))
  expect_identical(b$n_boot, c(0L, 200L))
  expect_true(is.na(b$ratio_lower[1]) && is.na(b$difference_lower[1]))
  expect_identical(b$ci_reason, c(NA_character_, NA_character_))
  # A's own TPR is the one whose replicates do not vary
  expect_identical(fm$ci_reason[fm$group == "A"],
                   c("bootstrap replicates do not vary in this group", NA))
})
