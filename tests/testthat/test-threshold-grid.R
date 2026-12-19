# The grid and the criterion as the help page states them, written out
# again here. If the two drift apart, these tests fail.
stated_grid <- function(grid_resolution) {
  round(seq(grid_resolution, 1 - grid_resolution, by = grid_resolution), 10)
}

# For each group: the grid value with the smallest cost, ties going to
# the lowest. `cost` takes a group's predictions, outcomes and a
# candidate threshold.
stated_choice <- function(fd, cost, grid_resolution = 0.01) {
  grid <- stated_grid(grid_resolution)
  vapply(fd$groups, function(grp) {
    idx <- fd$protected == grp
    costs <- vapply(grid, function(th) {
      cost(fd$predictions[idx], fd$labels[idx], th)
    }, numeric(1))
    grid[which.min(costs)]
  }, numeric(1))
}

grid_fd <- local({
  withr::local_seed(5)
  n <- 300L
  pred <- stats::runif(n)
  grp <- sample(c("A", "B", "C"), n, replace = TRUE)
  fairness_data(
    predictions = pred,
    labels = stats::rbinom(n, 1, ifelse(grp == "A", 0.25, 0.7) * pred),
    protected_attr = grp
  )
})

test_that("the candidates are the stated grid and nothing else", {
  for (res in c(0.01, 0.05, 0.1, 0.25, 0.3, 0.5)) {
    grid <- stated_grid(res)
    for (objective in c("equalized_odds", "demographic_parity")) {
      chosen <- threshold_optimize(grid_fd, objective = objective,
                                  grid_resolution = res)$thresholds
      expect_true(all(chosen %in% grid),
                  info = paste(objective, res))
    }
  }
  expect_equal(stated_grid(0.01), seq(0.01, 0.99, by = 0.01))
  expect_length(stated_grid(0.01), 99L)
  expect_equal(stated_grid(0.25), c(0.25, 0.5, 0.75))
  # the original threshold is a candidate only when the step divides it
  expect_false(0.5 %in% stated_grid(0.3))
  expect_true(0.7 %in% stated_grid(0.01))

  # At a threshold of 1 nobody is selected, so every target is 0. A
  # threshold of 1 would reach it, but it is not a candidate. A selects
  # one of its three records for every candidate above 0.505 and B one of
  # its three above 0.705; the lowest of these candidates is taken.
  top <- fairness_data(c(0.2, 0.505, 0.995, 0.3, 0.705, 0.992),
                       c(0L, 1L, 1L, 0L, 1L, 0L),
                       rep(c("A", "B"), each = 3), threshold = 1)
  expect_identical(sum(top$predicted_class), 0L)
  for (objective in c("equalized_odds", "demographic_parity")) {
    chosen <- threshold_optimize(top, objective = objective,
                                 min_accuracy = 0)$thresholds
    expect_true(all(chosen %in% stated_grid(0.01)), info = objective)
    expect_equal(chosen, c(A = 0.51, B = 0.71), info = objective)
  }

  # The mirror case: at a threshold of 0 everyone is selected, so the
  # target selection rate is 1. A threshold of 0 would reach it, but it
  # is not a candidate either; the lowest one that selects every record
  # is taken.
  bottom <- fairness_data(c(0.2, 0.4, 0.6, 0.8, 0.3, 0.5, 0.7, 0.9),
                          c(0L, 1L, 0L, 1L, 1L, 0L, 1L, 1L),
                          rep(c("A", "B"), each = 4), threshold = 0)
  expect_identical(sum(bottom$predicted_class), 8L)
  expect_equal(mean(bottom$predicted_class), 1)
  chosen <- threshold_optimize(bottom, objective = "demographic_parity",
                               min_accuracy = 0)$thresholds
  expect_equal(chosen, c(A = 0.01, B = 0.01))
})

test_that("a chosen threshold is the decimal it prints as", {
  # `seq()` alone returns candidates that differ from their printed
  # value in the last bits. The target here is one record of four in
  # each group. A holds a record at exactly 0.7, which the candidate
  # printed as 0.70 did not select, so that candidate reached the
  # target and was returned as a threshold of 0.70 that selected the
  # record when typed back in. On the rounded grid 0.7 selects it and
  # 0.71 is the lowest candidate that reaches the target.
  p <- c(0.7, 0.75, 0.2, 0.69, 0.8, 0.1, 0.2, 0.3)
  y <- c(1L, 1L, 0L, 0L, 1L, 0L, 0L, 1L)
  g <- rep(c("A", "B"), each = 4)
  fd <- fairness_data(p, y, g, threshold = 0.72)
  mit <- threshold_optimize(fd, objective = "demographic_parity",
                            min_accuracy = 0)
  expect_identical(unname(mit$thresholds[["A"]]), 0.71)
  expect_identical(mit$thresholds, round(mit$thresholds, 10))

  # the thresholds returned classify as the decimals they print as
  as_printed <- stats::setNames(as.numeric(trimws(format(mit$thresholds))),
                                names(mit$thresholds))
  expect_identical(
    fairness_data(p, y, g, threshold = mit$thresholds)$predicted_class,
    fairness_data(p, y, g, threshold = as_printed)$predicted_class
  )

  for (objective in c("equalized_odds", "demographic_parity")) {
    chosen <- threshold_optimize(grid_fd, objective = objective)$thresholds
    expect_identical(chosen, round(chosen, 10), info = objective)
  }
})

test_that("demographic parity matches the stated criterion", {
  target <- mean(grid_fd$predicted_class)
  cost <- function(pred, lab, th) abs(mean(pred >= th) - target)
  for (res in c(0.01, 0.05, 0.25)) {
    got <- threshold_optimize(grid_fd, objective = "demographic_parity",
                              grid_resolution = res)$thresholds
    expect_equal(got, stated_choice(grid_fd, cost, res), info = format(res))
  }
})

test_that("equalized odds matches the stated criterion", {
  positive <- grid_fd$labels == 1L
  selected <- grid_fd$predicted_class == 1L
  target_tpr <- sum(selected & positive) / sum(positive)
  target_fpr <- sum(selected & !positive) / sum(!positive)
  cost <- function(pred, lab, th) {
    sel <- pred >= th
    pos <- lab == 1L
    gap <- c(sum(sel & pos) / sum(pos) - target_tpr,
             sum(sel & !pos) / sum(!pos) - target_fpr)
    sum(abs(gap), na.rm = TRUE)
  }
  for (res in c(0.01, 0.05, 0.25)) {
    got <- threshold_optimize(grid_fd, grid_resolution = res)$thresholds
    expect_equal(got, stated_choice(grid_fd, cost, res), info = format(res))
  }
})

test_that("the targets are taken at the threshold of each group", {
  # the records of grid_fd with a threshold for each group: the targets
  # come from the classes at those thresholds
  carried <- c(A = 0.25, B = 0.7, C = 0.35)
  fd <- fairness_data(grid_fd$predictions, grid_fd$labels, grid_fd$protected,
                      threshold = carried)
  positive <- fd$labels == 1L
  selected <- fd$predicted_class == 1L
  target_sr <- mean(selected)
  target_tpr <- sum(selected & positive) / sum(positive)
  target_fpr <- sum(selected & !positive) / sum(!positive)
  # one threshold for every group would give other targets: the first of
  # the three, their mean and the last of them are each checked, because
  # each of those is a wrong target the tests would otherwise accept
  for (one in c(carried[[1L]], mean(carried), carried[[length(carried)]])) {
    at_one <- fd$predictions >= one
    expect_false(isTRUE(all.equal(target_sr, mean(at_one))), info = format(one))
    expect_false(isTRUE(all.equal(target_tpr,
                                  sum(at_one & positive) / sum(positive))),
                 info = format(one))
    expect_false(isTRUE(all.equal(target_fpr,
                                  sum(at_one & !positive) / sum(!positive))),
                 info = format(one))
  }

  dp_cost <- function(pred, lab, th) abs(mean(pred >= th) - target_sr)
  eo_cost <- function(pred, lab, th) {
    sel <- pred >= th
    pos <- lab == 1L
    gap <- c(sum(sel & pos) / sum(pos) - target_tpr,
             sum(sel & !pos) / sum(!pos) - target_fpr)
    sum(abs(gap), na.rm = TRUE)
  }
  for (res in c(0.01, 0.05, 0.25)) {
    dp <- threshold_optimize(fd, objective = "demographic_parity",
                             min_accuracy = 0, grid_resolution = res)
    expect_equal(dp$thresholds, stated_choice(fd, dp_cost, res),
                 info = format(res))
    eo <- threshold_optimize(fd, min_accuracy = 0, grid_resolution = res)
    expect_equal(eo$thresholds, stated_choice(fd, eo_cost, res),
                 info = format(res))
  }
})

test_that("a rate with no records behind it is left out of the sum", {
  # B has no negative record, so only its TPR gap enters the cost
  fd <- fairness_data(
    predictions = c(0.1, 0.3, 0.45, 0.6, 0.8, 0.9, 0.2, 0.4, 0.55, 0.7),
    labels = c(0L, 0L, 1L, 0L, 1L, 1L, 1L, 1L, 1L, 1L),
    protected_attr = c(rep("A", 6), rep("B", 4))
  )
  positive <- fd$labels == 1L
  selected <- fd$predicted_class == 1L
  target_tpr <- sum(selected & positive) / sum(positive)
  tpr_only <- function(pred, lab, th) abs(mean(pred >= th) - target_tpr)

  expect_warning(mit <- threshold_optimize(fd), "in part")
  expect_equal(mit$not_estimable$group, "B")
  expect_equal(mit$not_estimable$metric, "fpr")
  grid <- stated_grid(0.01)
  costs <- vapply(grid, function(th) tpr_only(fd$predictions[7:10], NULL, th),
                  numeric(1))
  expect_equal(unname(mit$thresholds[["B"]]), grid[which.min(costs)])
})

test_that("grid values equally close to the target go to the lowest", {
  # four records of A sit at 0.05 and one at 0.95, so every grid value
  # from 0.1 to 0.9 selects the same record of A and gives the same cost
  fd <- fairness_data(
    predictions = c(rep(0.05, 4), 0.95, 0.4, 0.45, 0.5, 0.55, 0.6),
    labels = c(0L, 0L, 1L, 1L, 1L, 0L, 0L, 1L, 1L, 1L),
    protected_attr = c(rep("A", 5), rep("B", 5))
  )
  chosen <- threshold_optimize(fd, objective = "demographic_parity",
                               grid_resolution = 0.1)$thresholds
  grid <- stated_grid(0.1)
  target <- mean(fd$predicted_class)
  costs <- vapply(grid, function(th) abs(mean(fd$predictions[1:5] >= th) -
                                           target), numeric(1))
  expect_equal(unname(chosen[["A"]]), grid[which.min(costs)])
  expect_gt(sum(costs == min(costs)), 1L)
})
