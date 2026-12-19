# Reference binning, written out: the rows plot_calibration() should
# produce for either rule, for groups with two or more distinct risks.
reference_bins <- function(fd, n_bins, binning = "equal_width") {
  out <- list()
  for (grp in fd$groups) {
    idx <- fd$protected == grp
    pred <- fd$predictions[idx]
    lab <- fd$labels[idx]
    probs <- seq(0, 1, length.out = n_bins + 1L)
    breaks <- if (binning == "quantile") {
      unique(stats::quantile(pred, probs = probs, names = FALSE))
    } else {
      probs
    }
    cuts <- cut(pred, breaks, include.lowest = TRUE)
    for (b in levels(cuts)) {
      keep <- cuts == b
      if (sum(keep) < 2) next
      out <- c(out, list(data.frame(
        group = grp, bin_mid = mean(pred[keep]),
        observed_rate = mean(lab[keep]), n = sum(keep)
      )))
    }
  }
  do.call(rbind, out)
}

# Wilson score interval, straight from the formula.
wilson <- function(x, n, level = 0.95) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  centre <- (x + z^2 / 2) / (n + z^2)
  half <- z / (n + z^2) * sqrt(x * (n - x) / n + z^2 / 4)
  c(centre - half, centre + half)
}

cal_fd <- local({
  withr::local_seed(21)
  n <- 400L
  # right-skewed risks, so equal-width bins are far from equal-count
  pred <- stats::rbeta(n, 1.5, 6)
  fairness_data(
    predictions = pred,
    labels = stats::rbinom(n, 1, pred),
    protected_attr = rep(c("A", "B"), each = n / 2)
  )
})

test_that("the default plot is the equal-width binning it always was", {
  # two records of A sit alone in high bins
  expect_message(p <- plot_calibration(cal_fd), "A: 2 of 200 records left out")
  want <- reference_bins(cal_fd, 10L)
  expect_identical(names(p$data), c("group", "bin_mid", "observed_rate", "n"))
  expect_identical(p$data$group, want$group)
  expect_identical(p$data$bin_mid, want$bin_mid)
  expect_identical(p$data$observed_rate, want$observed_rate)
  expect_identical(p$data$n, as.integer(want$n))
  # naming the default rule changes nothing
  expect_equal(
    suppressMessages(plot_calibration(cal_fd, binning = "equal_width"))$data,
    p$data
  )
  expect_length(ggplot2::ggplot_build(p)$data, 3L)

  # records exactly on the nine inner breaks, and records 0.05 below each:
  # a record on a break falls in the bin below it, so each of the first
  # nine bins holds the two records at its upper end
  breaks <- seq(0, 1, length.out = 11)
  inner <- breaks[2:10]
  on_breaks <- fairness_data(
    predictions = rep(c(inner, inner - 0.05), 2),
    labels = rep(c(0L, 1L), 18),
    protected_attr = rep(c("A", "B"), each = 18)
  )
  edges <- plot_calibration(on_breaks)$data
  want <- reference_bins(on_breaks, 10L)
  expect_identical(edges$bin_mid, want$bin_mid)
  expect_identical(edges$n, as.integer(want$n))
  a <- edges[edges$group == "A", ]
  expect_identical(a$n, rep(2L, 9))
  expect_equal(a$bin_mid, inner - 0.025)
})

test_that("quantile bins hold about the same number of records each", {
  quant <- plot_calibration(cal_fd, n_bins = 5L, binning = "quantile")$data
  want <- reference_bins(cal_fd, 5L, "quantile")
  expect_identical(quant$group, want$group)
  expect_identical(quant$bin_mid, want$bin_mid)
  expect_identical(quant$observed_rate, want$observed_rate)
  expect_identical(quant$n, as.integer(want$n))

  for (grp in c("A", "B")) {
    counts <- quant$n[quant$group == grp]
    expect_length(counts, 5L)
    expect_equal(sum(counts), 200L)
    expect_lte(max(counts) - min(counts), 2L)
  }
  # the same data in equal-width bins are much more unevenly filled
  wide <- plot_calibration(cal_fd, n_bins = 5L)$data
  expect_gt(max(wide$n) - min(wide$n), 2L)
})

test_that("quantile bins follow the records, equal-width bins the scale", {
  # all of a group's risks sit in the lowest equal-width bin
  fd <- fairness_data(
    predictions = c(seq(0.01, 0.09, length.out = 20),
                    seq(0.20, 0.90, length.out = 20)),
    labels = rep(c(0L, 1L), 20),
    protected_attr = rep(c("A", "B"), each = 20)
  )
  # B's lowest record sits on the break at 0.2, alone in the first bin
  expect_message(wide <- plot_calibration(fd, n_bins = 5L)$data,
                 "B: 1 of 20 records left out")
  expect_equal(nrow(wide[wide$group == "A", ]), 1L)
  quant <- plot_calibration(fd, n_bins = 5L, binning = "quantile")$data
  expect_equal(nrow(quant[quant$group == "A", ]), 5L)
})

test_that("quantile bins are cut at the type 7 quantiles", {
  # ten distinct risks in four bins. The type 7 quantiles at 1/4, 1/2 and
  # 3/4 lie at the order statistics 3.25, 5.5 and 7.75, so the bins hold
  # 3, 2, 2 and 3 records. Type 6 would cut at 2.75, 5.5 and 8.25 and give
  # 2, 3, 3 and 2.
  fd <- fairness_data(
    predictions = c(seq(0.05, 0.95, length.out = 10),
                    seq(0.1, 0.8, length.out = 10)),
    labels = rep(c(0L, 1L), 10),
    protected_attr = rep(c("A", "B"), each = 10)
  )
  quant <- plot_calibration(fd, n_bins = 4L, binning = "quantile")$data
  expect_identical(quant$n, rep(c(3L, 2L, 2L, 3L), 2))
  want <- reference_bins(fd, 4L, "quantile")
  expect_identical(quant$bin_mid, want$bin_mid)
  expect_identical(quant$observed_rate, want$observed_rate)
})

test_that("tied predictions give fewer quantile bins than asked for", {
  fd <- fairness_data(
    predictions = c(rep(0.2, 8), rep(0.6, 8), rep(0.3, 8), rep(0.9, 8)),
    labels = rep(c(0L, 1L), 16),
    protected_attr = rep(c("A", "B"), each = 16)
  )
  # two distinct risks per group leave one break between the end points
  quant <- plot_calibration(fd, n_bins = 10L, binning = "quantile")$data
  expect_equal(nrow(quant), 4L)
  expect_equal(quant$n, rep(8L, 4))

  # a group with one risk only forms a single bin, as with equal widths,
  # rather than dropping out of the plot
  flat <- fairness_data(
    predictions = c(rep(0.4, 10), seq(0.1, 0.9, length.out = 10)),
    labels = rep(c(0L, 1L), 10),
    protected_attr = rep(c("A", "B"), each = 10)
  )
  quant <- plot_calibration(flat, n_bins = 4L, binning = "quantile")$data
  a <- quant[quant$group == "A", ]
  expect_identical(a$n, 10L)
  expect_equal(a$bin_mid, 0.4)
  expect_equal(a$observed_rate, 0.5)
  expect_equal(nrow(quant[quant$group == "B", ]), 4L)
  wide <- plot_calibration(flat, n_bins = 4L)$data
  expect_equal(wide[wide$group == "A", ], a)

  # every prediction equal: one bin per group
  same <- plot_calibration(
    fairness_data(rep(0.4, 10), rep(c(0L, 1L), 5),
                  rep(c("A", "B"), each = 5)),
    binning = "quantile", ci = TRUE
  )$data
  expect_identical(same$group, c("A", "B"))
  expect_identical(same$n, c(5L, 5L))
  expect_equal(same$observed_rate, c(0.4, 0.6))
  # a group of one record still has no bin of two
  expect_error(
    plot_calibration(fairness_data(c(0.2, 0.7), c(0L, 1L), c("A", "B")),
                     binning = "quantile"),
    "2 or more records"
  )
})

test_that("the Wilson limits are those of the score interval", {
  # hand computation, x = 3 of n = 10 at 95%: z = 1.959963985,
  # centre = 4.92072941 / 13.84145882, half width = 1.959963985 /
  # 13.84145882 * sqrt(2.1 + 0.960364705)
  expect_equal(.wilson_interval(3, 10, 0.95)$lower, 0.1077913,
               tolerance = 1e-6)
  expect_equal(.wilson_interval(3, 10, 0.95)$upper, 0.6032219,
               tolerance = 1e-6)

  for (x in c(0, 1, 3, 5, 9, 10)) {
    both <- .wilson_interval(x, 10, 0.95)
    expect_equal(c(both$lower, both$upper), wilson(x, 10, 0.95))
    # prop.test without the continuity correction is the score interval
    ref <- stats::prop.test(x, 10, correct = FALSE)$conf.int
    expect_equal(c(both$lower, both$upper), as.numeric(ref),
                 tolerance = 1e-10)
  }
  wide <- .wilson_interval(3, 10, 0.99)
  narrow <- .wilson_interval(3, 10, 0.80)
  expect_lt(wide$lower, narrow$lower)
  expect_gt(wide$upper, narrow$upper)
  # the limits stay inside [0, 1] where a Wald interval would not
  all_events <- .wilson_interval(10, 10, 0.95)
  expect_lt(all_events$upper, 1 + 1e-12)
  expect_gt(all_events$lower, 0)

  # with no event the lower limit is 0, with all events the upper limit
  # is 1, exactly and not a rounding error away on either side
  for (n in c(2, 5, 7, 10, 24, 25, 100)) {
    for (level in c(0.8, 0.9, 0.95, 0.99)) {
      expect_identical(.wilson_interval(0, n, level)$lower, 0)
      expect_identical(.wilson_interval(n, n, level)$upper, 1)
      every <- .wilson_interval(0:n, n, level)
      expect_true(all(every$lower >= 0 & every$upper <= 1))
      expect_true(all(every$lower < every$upper))
    }
  }
})

test_that("ci = TRUE adds the limits of each bin and a layer for them", {
  plain <- plot_calibration(cal_fd, n_bins = 5L)
  with_ci <- plot_calibration(cal_fd, n_bins = 5L, ci = TRUE)
  expect_identical(names(with_ci$data),
                   c("group", "bin_mid", "observed_rate", "n",
                     "rate_lower", "rate_upper"))
  expect_equal(with_ci$data[, names(plain$data)], plain$data)
  expect_length(ggplot2::ggplot_build(with_ci)$data, 4L)

  events <- round(with_ci$data$observed_rate * with_ci$data$n)
  want <- mapply(wilson, events, with_ci$data$n, MoreArgs = list(level = 0.95))
  expect_equal(with_ci$data$rate_lower, want[1, ])
  expect_equal(with_ci$data$rate_upper, want[2, ])
  expect_true(all(with_ci$data$rate_lower <= with_ci$data$observed_rate))
  expect_true(all(with_ci$data$rate_upper >= with_ci$data$observed_rate))

  # another level gives the limits of that level, and a narrower level
  # narrower limits
  at_80 <- plot_calibration(cal_fd, n_bins = 5L, ci = TRUE, ci_level = 0.80)
  want_80 <- mapply(wilson, events, at_80$data$n,
                    MoreArgs = list(level = 0.80))
  expect_equal(at_80$data$rate_lower, want_80[1, ])
  expect_equal(at_80$data$rate_upper, want_80[2, ])
  expect_true(all(at_80$data$rate_lower >= with_ci$data$rate_lower))
  expect_true(all(at_80$data$rate_upper <= with_ci$data$rate_upper))
})

test_that("records in bins of fewer than two are reported", {
  # ten distinct risks per group in eight quantile bins: the first and the
  # last bin hold two records each, the six between them one each
  fd <- fairness_data(
    predictions = c(seq(0.05, 0.95, length.out = 10),
                    seq(0.1, 0.8, length.out = 10)),
    labels = rep(c(0L, 1L), 10),
    protected_attr = rep(c("A", "B"), each = 10)
  )
  msgs <- capture_messages(
    d <- plot_calibration(fd, n_bins = 8L, binning = "quantile")$data
  )
  expect_length(msgs, 1L)
  expect_match(msgs, "fewer than 2 records are not drawn")
  expect_match(msgs, "A: 6 of 10 records left out")
  expect_match(msgs, "B: 6 of 10 records left out")
  expect_identical(d$n, rep(2L, 4))

  # equal-width bins: B's record at 0.95 is alone in its bin. The empty
  # bins leave no record out, and A, whose bins hold two each, is not named.
  fd2 <- fairness_data(c(0.12, 0.14, 0.31, 0.33, 0.05, 0.06, 0.07, 0.95),
                       c(0L, 1L, 0L, 1L, 0L, 1L, 0L, 1L),
                       rep(c("A", "B"), each = 4))
  msgs <- capture_messages(plot_calibration(fd2))
  expect_length(msgs, 1L)
  expect_match(msgs, "B: 1 of 4 records left out")
  expect_no_match(msgs, "A:")

  # braces in a group name are escaped: cli would read them as markup
  fd3 <- fairness_data(c(0.12, 0.14, 0.31, 0.33, 0.05, 0.06, 0.07, 0.95),
                       c(0L, 1L, 0L, 1L, 0L, 1L, 0L, 1L),
                       rep(c("A", "{x}"), each = 4))
  msgs <- capture_messages(plot_calibration(fd3))
  expect_length(msgs, 1L)
  expect_match(msgs, "{x}: 1 of 4 records left out.", fixed = TRUE)

  # nothing is said when every record is drawn
  expect_no_message(plot_calibration(cal_fd, n_bins = 5L, binning = "quantile"))
})

test_that("the binning rule, ci and ci_level are checked", {
  expect_error(plot_calibration(cal_fd, binning = "deciles"), "equal_width")
  expect_error(plot_calibration(cal_fd, ci = NA), "ci")
  expect_error(plot_calibration(cal_fd, ci = "yes"), "ci")
  expect_error(plot_calibration(cal_fd, ci = TRUE, ci_level = 1), "ci_level")
  expect_error(plot_calibration(cal_fd, ci = TRUE, ci_level = 0), "ci_level")
  expect_error(plot_calibration(cal_fd, n_bins = 2.5), "n_bins")
})
