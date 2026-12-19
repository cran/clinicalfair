# The default reference group as the help page of fairness_data() states
# it: the group with the highest selection rate at the threshold of each
# group, the first in sorted order among equals, and nothing else.

test_that("the default reference is the group selected most often", {
  # selection rates at 0.5: A 1/4, B 3/4, C 2/4
  pred <- c(0.9, 0.1, 0.2, 0.3, 0.9, 0.8, 0.7, 0.1, 0.9, 0.8, 0.2, 0.1)
  lab <- rep(c(1L, 0L), 6)
  grp <- rep(c("A", "B", "C"), each = 4)
  fd <- fairness_data(pred, lab, grp)
  rates <- tapply(pred >= 0.5, grp, mean)
  expect_identical(fd$reference_group, "B")
  expect_identical(fd$reference_group, names(rates)[rates == max(rates)])

  # the outcomes play no part: any labels give the same reference
  expect_identical(fairness_data(pred, rev(lab), grp)$reference_group, "B")
  expect_identical(
    fairness_data(pred, c(1L, rep(0L, 11)), grp)$reference_group, "B"
  )
  # against it no selection-rate ratio is above 1
  fm <- fairness_metrics(fd, metrics = "selection_rate")
  expect_equal(fm$ratio, c(1 / 3, 1, 2 / 3))
  expect_true(all(fm$ratio <= 1))
})

test_that("the default reference depends on the data and the threshold", {
  pred <- c(0.9, 0.6, 0.6, 0.1, 0.9, 0.8, 0.4, 0.1)
  lab <- rep(c(1L, 0L), 4)
  grp <- rep(c("A", "B"), each = 4)
  # at 0.5 A is selected at 3/4 and B at 2/4; at 0.7 A at 1/4, B at 2/4
  expect_identical(fairness_data(pred, lab, grp, 0.5)$reference_group, "A")
  expect_identical(fairness_data(pred, lab, grp, 0.7)$reference_group, "B")
  # a threshold for each group: the rates are taken at those
  by_group <- c(A = 0.95, B = 0.05)
  rates <- tapply(pred >= by_group[grp], grp, mean)
  expect_equal(as.numeric(rates), c(0, 1))
  expect_identical(
    fairness_data(pred, lab, grp, threshold = by_group)$reference_group, "B"
  )
  # other records of the same groups: another reference
  expect_identical(fairness_data(1 - pred, lab, grp)$reference_group, "B")
  # group size plays no part: one record selected out of one beats 3 of 4
  expect_identical(
    fairness_data(c(pred, 0.6), c(lab, 1L), c(grp, "C"))$reference_group, "C"
  )
})

test_that("groups with the same highest rate: the first in sorted order", {
  pred <- c(0.9, 0.1, 0.9, 0.1, 0.9, 0.1, 0.2, 0.1)
  lab <- rep(c(1L, 0L), 4)
  # Y, M and B are selected at a rate of one half, K at none
  grp <- rep(c("Y", "M", "B", "K"), each = 2)
  fd <- fairness_data(pred, lab, grp)
  expect_identical(fd$groups, c("B", "K", "M", "Y"))
  expect_identical(fd$reference_group, "B")
  # the order of the rows and of factor levels does not matter
  expect_identical(fairness_data(rev(pred), rev(lab),
                                 rev(grp))$reference_group, "B")
  expect_identical(
    fairness_data(pred, lab,
                  factor(grp, levels = c("Y", "M", "K", "B")))$reference_group,
    "B"
  )
})

test_that("the default reference of compas_sim is the group flagged most", {
  fd <- fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                      compas_sim$race)
  expect_identical(fd$reference_group, "Black")
  fm <- fairness_metrics(fd, metrics = c("selection_rate", "fpr"))
  # a positive prediction is adverse here, and the reference carries it
  # most often: the ratios of the other group are below 1 for the
  # selection rate and for the false positive rate alike
  other <- fm[fm$group != "Black", ]
  expect_true(all(other$ratio < 1))
  # naming the reference turns the comparison around, not the values
  named <- fairness_metrics(
    fairness_data(compas_sim$risk_score, compas_sim$recidivism,
                  compas_sim$race, reference_group = "White"),
    metrics = c("selection_rate", "fpr")
  )
  expect_identical(named$value, fm$value)
  expect_equal(named$ratio[named$group == "Black"],
               1 / other$ratio[other$group == "White"])
})
