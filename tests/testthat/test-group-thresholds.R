pred <- c(0.10, 0.35, 0.45, 0.55, 0.75, 0.95,
          0.15, 0.25, 0.50, 0.60, 0.85, 0.90)
lab <- c(0L, 0L, 1L, 0L, 1L, 1L, 0L, 1L, 0L, 1L, 0L, 1L)
grp <- rep(c("A", "B"), each = 6)

test_that("a single threshold is stored and used as before", {
  one <- fairness_data(pred, lab, grp, threshold = 0.5)
  expect_identical(one$threshold, 0.5)
  expect_null(names(one$threshold))
  expect_identical(one$predicted_class, as.integer(pred >= 0.5))
  # the default and an explicit 0.5 give the same object
  expect_identical(fairness_data(pred, lab, grp), one)

  # a named threshold that happens to agree gives the same classes
  named <- fairness_data(pred, lab, grp, threshold = c(A = 0.5, B = 0.5))
  expect_identical(named$predicted_class, one$predicted_class)
  expect_identical(named$threshold, c(A = 0.5, B = 0.5))
})

test_that("a single number with a name is still one threshold for all", {
  # quantile() names its result "75%"; such a number was accepted as one
  # threshold before thresholds by group existed, and still is
  cut_off <- stats::quantile(pred, 0.75)
  fd <- fairness_data(pred, lab, grp, threshold = cut_off)
  expect_identical(fd$threshold, cut_off)
  expect_identical(fd$predicted_class, as.integer(pred >= unname(cut_off)))

  # the name changes nothing downstream
  plain <- fairness_data(pred, lab, grp)
  labelled <- fairness_data(pred, lab, grp, threshold = c(cut = 0.5))
  expect_identical(labelled$threshold, c(cut = 0.5))
  expect_identical(labelled$predicted_class, plain$predicted_class)
  some <- c("selection_rate", "tpr", "net_benefit")
  expect_identical(fairness_metrics(labelled, metrics = some),
                   fairness_metrics(plain, metrics = some))
  expect_identical(threshold_optimize(labelled, grid_resolution = 0.05),
                   threshold_optimize(plain, grid_resolution = 0.05))

  # a single number named after a group is a threshold for that group
  # only, and the other group has none
  expect_error(fairness_data(pred, lab, grp, threshold = c(B = 0.4)),
               "No threshold for")
})

test_that("a named threshold classifies each group at its own value", {
  fd <- fairness_data(pred, lab, grp, threshold = c(A = 0.4, B = 0.8))
  want <- as.integer(ifelse(grp == "A", pred >= 0.4, pred >= 0.8))
  expect_identical(fd$predicted_class, want)
  expect_identical(fd$threshold, c(A = 0.4, B = 0.8))

  # the order of the names does not matter: the result is sorted by group
  swapped <- fairness_data(pred, lab, grp, threshold = c(B = 0.8, A = 0.4))
  expect_identical(swapped$predicted_class, fd$predicted_class)
  expect_identical(swapped$threshold, fd$threshold)
})

test_that("every group needs a threshold named after it", {
  expect_error(fairness_data(pred, lab, grp, threshold = c(A = 0.4)),
               "No threshold for")
  expect_error(fairness_data(pred, lab, grp,
                             threshold = c(A = 0.4, A = 0.5, B = 0.6)),
               "Named more than once")
  # a vector without names cannot be matched to the groups
  expect_error(fairness_data(pred, lab, grp, threshold = c(0.4, 0.8)),
               "named vector")
  expect_error(fairness_data(pred, lab, grp, threshold = c(A = 0.4, 0.8)),
               "No threshold for")
  expect_error(fairness_data(pred, lab, grp, threshold = c(A = 0.4, 0.8)),
               "1 value without a name")
  # a value without a name is an error even when every group has one
  expect_error(fairness_data(pred, lab, grp,
                             threshold = c(A = 0.4, B = 0.5, 0.8)),
               "1 value without a name")
  expect_error(fairness_data(pred, lab, grp,
                             threshold = stats::setNames(c(0.4, 0.5, 0.8),
                                                         c("A", "B", NA))),
               "1 value without a name")
  # a misspelled group is named in the error, beside the group it leaves out
  err <- expect_error(fairness_data(pred, lab, grp,
                                    threshold = c(A = 0.4, b = 0.8)))
  expect_match(conditionMessage(err), "No threshold for")
  expect_match(conditionMessage(err), "Not a group: \"b\"")
})

test_that("thresholds for groups that are not in the data are dropped", {
  # thresholds chosen on data with groups A, B and C, used on records of
  # A and B only
  expect_message(
    fd <- fairness_data(pred, lab, grp,
                        threshold = c(A = 0.4, B = 0.5, C = 0.6)),
    "Not a group: \"C\""
  )
  expect_identical(fd$threshold, c(A = 0.4, B = 0.5))
  expect_identical(fd$predicted_class,
                   as.integer(ifelse(grp == "A", pred >= 0.4, pred >= 0.5)))
  expect_identical(
    fd, suppressMessages(fairness_data(pred, lab, grp,
                                       threshold = c(C = 0.6, B = 0.5,
                                                     A = 0.4)))
  )
  # nothing is said when every name is a group
  expect_no_message(fairness_data(pred, lab, grp, threshold = c(A = 0.4,
                                                                B = 0.5)))
  # a value named for an absent group cannot stand in for a missing one
  expect_error(fairness_data(pred, lab, grp, threshold = c(A = 0.4, C = 0.6)),
               "No threshold for \"B\"")
})

test_that("every threshold must be a number between 0 and 1", {
  expect_error(fairness_data(pred, lab, grp, threshold = c(A = 1.5, B = 0.5)),
               "between 0 and 1")
  expect_error(fairness_data(pred, lab, grp, threshold = c(A = -0.1, B = 0.5)),
               "between 0 and 1")
  expect_error(fairness_data(pred, lab, grp,
                             threshold = c(A = NA_real_, B = 0.5)),
               "between 0 and 1")
  expect_error(fairness_data(pred, lab, grp, threshold = c(A = Inf, B = 0.5)),
               "between 0 and 1")
  expect_error(fairness_data(pred, lab, grp, threshold = c(A = "0.4", B = "1")),
               "must be a number or a named numeric vector")
  expect_error(fairness_data(pred, lab, grp, threshold = "0.5"),
               "must be a number or a named numeric vector")
  # a single number outside the range keeps its own message
  expect_error(fairness_data(pred, lab, grp, threshold = 1.5),
               "single number between 0 and 1")
  # the end points are allowed, as for a single threshold
  ends <- fairness_data(pred, lab, grp, threshold = c(A = 0, B = 1))
  expect_identical(ends$predicted_class,
                   as.integer(ifelse(grp == "A", TRUE, pred >= 1)))
})

test_that("a named threshold is reported as the reference group is chosen", {
  # B is selected far less often at 0.8, so A becomes the reference
  fd <- fairness_data(pred, lab, grp, threshold = c(A = 0.4, B = 0.8))
  expect_identical(fd$reference_group, "A")
  expect_identical(
    fairness_data(pred, lab, grp, threshold = c(A = 0.9, B = 0.2))$
      reference_group,
    "B"
  )
})

test_that("the metrics of a group use that group's threshold", {
  fd <- fairness_data(pred, lab, grp, threshold = c(A = 0.4, B = 0.8))
  fm <- fairness_metrics(fd, metrics = c("selection_rate", "net_benefit"))
  value <- function(g, m) fm$value[fm$group == g & fm$metric == m]

  expect_equal(value("A", "selection_rate"), mean(pred[grp == "A"] >= 0.4))
  expect_equal(value("B", "selection_rate"), mean(pred[grp == "B"] >= 0.8))

  benefit <- function(g, th) {
    p <- pred[grp == g]
    y <- lab[grp == g]
    sel <- p >= th
    sum(sel & y == 1L) / length(y) -
      sum(sel & y == 0L) / length(y) * th / (1 - th)
  }
  expect_equal(value("A", "net_benefit"), benefit("A", 0.4))
  expect_equal(value("B", "net_benefit"), benefit("B", 0.8))
  # the weight differs between the groups, so one threshold cannot give both
  expect_false(isTRUE(all.equal(value("B", "net_benefit"), benefit("B", 0.4))))
})

test_that("net benefit is not estimable in a group whose threshold is 1", {
  fd <- fairness_data(pred, lab, grp, threshold = c(A = 1, B = 0.5))
  fm <- fairness_metrics(fd, metrics = "net_benefit")
  expect_identical(fm$value[fm$group == "A"], NA_real_)
  expect_identical(fm$status[fm$group == "A"], "not_estimable")
  expect_match(fm$reason[fm$group == "A"], "threshold is 1")
  expect_false(is.na(fm$value[fm$group == "B"]))
  expect_identical(fm$status[fm$group == "B"], "ok")
})

test_that("the thresholds of threshold_optimize() run on held-out records", {
  withr::local_seed(3)
  n <- 400L
  p <- stats::runif(n)
  g <- rep(c("A", "B"), length.out = n)
  y <- stats::rbinom(n, 1, ifelse(g == "A", 0.3 * p, 0.8 * p))
  # the folds alternate in pairs so that both groups fall in both
  fold <- rep(c("dev", "dev", "eval", "eval"), length.out = n)

  dev <- fairness_data(p[fold == "dev"], y[fold == "dev"], g[fold == "dev"])
  chosen <- threshold_optimize(dev)$thresholds
  expect_named(chosen, c("A", "B"))

  held <- fairness_data(p[fold == "eval"], y[fold == "eval"], g[fold == "eval"],
                        threshold = chosen)
  expect_identical(held$threshold, chosen[sort(names(chosen))])
  idx_a <- fold == "eval" & g == "A"
  expect_identical(
    held$predicted_class[g[fold == "eval"] == "A"],
    as.integer(p[idx_a] >= chosen[["A"]])
  )
  # the selection rate on the held-out records is the one of that threshold
  fm <- fairness_metrics(held, metrics = "selection_rate")
  expect_equal(fm$value[fm$group == "B"],
               mean(p[fold == "eval" & g == "B"] >= chosen[["B"]]))

  # held-out records without one of the groups take the thresholds of the
  # groups they have
  g3 <- rep(c("A", "B", "C"), length.out = n)
  dev3 <- fairness_data(p[fold == "dev"], y[fold == "dev"], g3[fold == "dev"])
  chosen3 <- threshold_optimize(dev3)$thresholds
  keep <- fold == "eval" & g3 != "C"
  expect_message(
    held3 <- fairness_data(p[keep], y[keep], g3[keep], threshold = chosen3),
    "Not a group: \"C\""
  )
  expect_identical(held3$threshold, chosen3[c("A", "B")])
  expect_identical(held3$predicted_class,
                   as.integer(p[keep] >= chosen3[g3[keep]]))
})

test_that("threshold_optimize() reverts to the thresholds it was given", {
  # accuracy at the given thresholds is 0.75 and at the searched ones
  # 2/3, so a floor of 0.7 sends the given ones back
  given <- c(A = 0.45, B = 0.25)
  fd <- fairness_data(pred, lab, grp, threshold = given)
  expect_warning(mit <- threshold_optimize(fd, min_accuracy = 0.7),
                 "Reverting")
  expect_identical(mit$status, "reverted")
  expect_identical(mit$thresholds, given)
  expect_equal(mit$accuracy_before, 0.75)
  expect_equal(mit$accuracy_after, mit$accuracy_before)
})

test_that("printing a fairness_data shows one line per group threshold", {
  fd <- fairness_data(pred, lab, grp, threshold = c(A = 0.4, B = 0.8))
  out <- cli::cli_fmt(print(fd))
  expect_true(any(grepl("A: 0.4", out, fixed = TRUE)))
  expect_true(any(grepl("B: 0.8", out, fixed = TRUE)))

  one <- cli::cli_fmt(print(fairness_data(pred, lab, grp)))
  expect_true(any(grepl("Threshold: 0.5", one, fixed = TRUE)))
})
