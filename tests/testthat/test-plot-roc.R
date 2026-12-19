# Reference curve, computed the slow way: one cut at every distinct
# predicted value, each count taken from scratch.
slow_roc <- function(pred, lab) {
  n_pos <- sum(lab == 1L)
  n_neg <- sum(lab == 0L)
  cuts <- sort(unique(pred), decreasing = TRUE)
  tibble::tibble(
    fpr = c(0, vapply(cuts, function(th) sum(pred >= th & lab == 0L) / n_neg,
                      numeric(1))),
    tpr = c(0, vapply(cuts, function(th) sum(pred >= th & lab == 1L) / n_pos,
                      numeric(1)))
  )
}

# Area under a polygonal curve given by its points, trapezoid rule.
trapezoid <- function(fpr, tpr) {
  n <- length(tpr)
  sum(diff(fpr) * (tpr[-n] + tpr[-1L]) / 2)
}

curves <- function(fd) {
  d <- plot_roc(fd)$data
  lapply(split(d[, c("fpr", "tpr")], d$group), function(x) {
    tibble::as_tibble(x)
  })
}

# A few data sets with ties, scores at the end points of [0, 1], and
# groups of different size and prevalence.
roc_cases <- local({
  list(
    ties = fairness_data(
      predictions = c(0.1, 0.3, 0.3, 0.4, 0.4, 0.4, 0.9, 1, 1,
                      0.2, 0.2, 0.5, 0.5, 0.7, 0.7, 0.7, 0.8, 0.95),
      labels = c(0L, 0L, 1L, 0L, 1L, 1L, 0L, 1L, 1L,
                 1L, 0L, 0L, 1L, 1L, 0L, 1L, 0L, 1L),
      protected_attr = rep(c("A", "B"), each = 9)
    ),
    end_points = fairness_data(
      predictions = c(0, 0, 0.5, 1, 1, 1, 0, 0.25, 0.5, 0.75, 1, 1),
      labels = c(0L, 1L, 0L, 1L, 0L, 1L, 1L, 0L, 1L, 0L, 1L, 0L),
      protected_attr = rep(c("A", "B"), each = 6)
    ),
    one_sided = fairness_data(
      predictions = c(0.2, 0.2, 0.2, 0.2, 0.8, 0.3, 0.3, 0.9, 0.9, 0.9),
      labels = c(0L, 0L, 0L, 1L, 1L, 1L, 0L, 1L, 1L, 1L),
      protected_attr = c(rep("A", 5), rep("B", 5))
    ),
    random = local({
      withr::local_seed(11)
      n <- 300
      pred <- round(stats::runif(n), 2)
      fairness_data(
        predictions = pred,
        labels = stats::rbinom(n, 1, 0.2 + 0.6 * pred),
        protected_attr = sample(c("A", "B", "C"), n, replace = TRUE)
      )
    })
  )
})

test_that("the curve is the exact empirical ROC of each group", {
  for (nm in names(roc_cases)) {
    fd <- roc_cases[[nm]]
    drawn <- curves(fd)
    for (grp in names(drawn)) {
      idx <- fd$protected == grp
      want <- slow_roc(fd$predictions[idx], fd$labels[idx])
      expect_identical(drawn[[grp]]$fpr, want$fpr,
                       info = paste(nm, grp, "fpr"))
      expect_identical(drawn[[grp]]$tpr, want$tpr,
                       info = paste(nm, grp, "tpr"))
    }
  }
})

test_that("the curve has one point per distinct score, after (0, 0)", {
  fd <- roc_cases$ties
  drawn <- curves(fd)
  for (grp in names(drawn)) {
    pred <- fd$predictions[fd$protected == grp]
    expect_equal(nrow(drawn[[grp]]), length(unique(pred)) + 1L)
  }
  # the cuts run from the highest score down, so the curve is monotone
  # and runs from (0, 0) to (1, 1)
  for (path in drawn) {
    expect_identical(path$fpr[1], 0)
    expect_identical(path$tpr[1], 0)
    expect_identical(path$fpr[nrow(path)], 1)
    expect_identical(path$tpr[nrow(path)], 1)
    expect_true(all(diff(path$fpr) >= 0))
    expect_true(all(diff(path$tpr) >= 0))
  }
})

test_that("records of both classes at one score give a diagonal segment", {
  # A: 0.4 is held by one negative and two positive records, so the
  # segment into the cut at 0.4 rises and moves right at once
  a <- curves(roc_cases$ties)$A
  expect_equal(a$fpr, c(0, 0, 0.25, 0.5, 0.75, 1))
  expect_equal(a$tpr, c(0, 0.4, 0.4, 0.8, 1, 1))
  step <- which(a$fpr == 0.5)
  expect_gt(a$tpr[step] - a$tpr[step - 1L], 0)
  expect_gt(a$fpr[step] - a$fpr[step - 1L], 0)
})

test_that("the curve matches yardstick::roc_curve()", {
  skip_if_not_installed("yardstick", "1.4.0")
  for (nm in names(roc_cases)) {
    fd <- roc_cases[[nm]]
    drawn <- curves(fd)
    for (grp in names(drawn)) {
      idx <- fd$protected == grp
      ref <- yardstick::roc_curve(
        data.frame(truth = factor(fd$labels[idx], levels = c(1, 0)),
                   est = fd$predictions[idx]),
        truth = "truth", "est"
      )
      # yardstick orders by increasing threshold and adds a cut at -Inf,
      # which repeats the point of the lowest score
      want <- unique(data.frame(fpr = rev(1 - ref$specificity),
                                tpr = rev(ref$sensitivity)))
      expect_equal(drawn[[grp]]$fpr, want$fpr, info = paste(nm, grp))
      expect_equal(drawn[[grp]]$tpr, want$tpr, info = paste(nm, grp))
    }
  }
})

test_that("the area under the drawn points is the AUC of the package", {
  for (nm in names(roc_cases)) {
    fd <- roc_cases[[nm]]
    fm <- fairness_metrics(fd, metrics = "auc")
    auc <- stats::setNames(fm$value, fm$group)
    drawn <- curves(fd)
    for (grp in names(drawn)) {
      area <- trapezoid(drawn[[grp]]$fpr, drawn[[grp]]$tpr)
      expect_equal(area, unname(auc[[grp]]), tolerance = 1e-10,
                   info = paste(nm, grp))
    }
  }
})

test_that("a group of 20,000 records is drawn without a cut-by-cut loop", {
  skip_on_cran()
  withr::local_seed(4)
  n <- 20000L
  pred <- stats::runif(n)
  fd <- fairness_data(
    predictions = c(pred, stats::runif(50)),
    labels = c(stats::rbinom(n, 1, pred), stats::rbinom(50, 1, 0.5)),
    protected_attr = c(rep("A", n), rep("B", 50))
  )
  # one cut per distinct score costs O(n) counts each; the cumulative
  # form costs one sort. On one machine the sort took well under a
  # second, the cut-by-cut loop about 21 seconds.
  elapsed <- system.time(d <- plot_roc(fd)$data)[["elapsed"]]
  expect_lt(elapsed, 5)
  a <- d[d$group == "A", ]
  expect_equal(nrow(a), length(unique(pred)) + 1L)
  auc <- fairness_metrics(fd, metrics = "auc")
  expect_equal(trapezoid(a$fpr, a$tpr), auc$value[auc$group == "A"],
               tolerance = 1e-10)
})
