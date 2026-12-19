crossed_data <- function() {
  withr::local_seed(42)
  n <- 400
  list(
    p = runif(n),
    y = rbinom(n, 1, 0.3),
    race = sample(c("White", "Black"), n, replace = TRUE),
    sex = sample(c("Male", "Female"), n, replace = TRUE)
  )
}

test_that("the default reference is the cell with the highest selection rate", {
  d <- crossed_data()
  res <- intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex)
  cell <- paste(d$race, d$sex, sep = " x ")
  rates <- tapply(as.integer(d$p >= 0.5), cell, mean)
  expect_identical(attr(res, "reference_group"), names(which.max(rates)))

  # the same table as fairness_metrics() on the crossed groups
  direct <- fairness_metrics(fairness_data(d$p, d$y, cell))
  expect_identical(res, direct)
  expect_identical(names(res), c("group", "metric", "value", "ratio",
                                 "difference", "n", "status", "reason"))
})

test_that("reference_group names the cell to compare with", {
  d <- crossed_data()
  res <- intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex,
                                 reference_group = "White x Female")
  expect_identical(attr(res, "reference_group"), "White x Female")
  ref <- res[res$group == "White x Female", ]
  expect_equal(ref$ratio, rep(1, 7))
  expect_equal(ref$difference, rep(0, 7))

  # values do not depend on the reference; comparisons do
  default <- intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex)
  expect_false(identical(attr(default, "reference_group"), "White x Female"))
  expect_identical(res$value, default$value)
  expect_false(isTRUE(all.equal(res$ratio, default$ratio)))
  cell <- paste(d$race, d$sex, sep = " x ")
  direct <- fairness_metrics(
    fairness_data(d$p, d$y, cell, reference_group = "White x Female")
  )
  expect_identical(res, direct)
})

test_that("an unknown or dropped reference cell is an error", {
  d <- crossed_data()
  expect_error(
    intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex,
                            reference_group = "White"),
    "not found"
  )
  expect_error(
    intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex,
                            reference_group = c("White x Male",
                                                "Black x Male")),
    "reference_group"
  )
  # a cell of five records is dropped and cannot be the reference
  race <- d$race
  sex <- d$sex
  small <- which(race == "White" & sex == "Male")
  race[small[-(1:5)]] <- "Black"
  expect_error(
    suppressWarnings(
      intersectional_fairness(d$p, d$y, race = race, sex = sex,
                              reference_group = "White x Male")
    ),
    "min_group_size"
  )
  # with a lower minimum it is kept, and can be named
  res <- intersectional_fairness(d$p, d$y, race = race, sex = sex,
                                 min_group_size = 5,
                                 reference_group = "White x Male")
  expect_identical(attr(res, "reference_group"), "White x Male")
})

test_that("the interval arguments are passed on", {
  d <- crossed_data()
  cell <- paste(d$race, d$sex, sep = " x ")
  withr::local_seed(9)
  state <- .Random.seed
  res <- intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex,
                                 reference_group = "Black x Male",
                                 ci = TRUE, n_boot = 150, ci_level = 0.9,
                                 seed = 21)
  expect_identical(.Random.seed, state)
  direct <- fairness_metrics(
    fairness_data(d$p, d$y, cell, reference_group = "Black x Male"),
    ci = TRUE, n_boot = 150, ci_level = 0.9, seed = 21
  )
  expect_identical(res, direct)
  expect_true(all(c("ci_lower", "ratio_lower", "difference_upper") %in%
                    names(res)))

  # four cells and seven metrics: 21 comparisons
  adj <- suppressMessages(
    intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex,
                            ci = TRUE, n_boot = 150, adjust = "bonferroni",
                            seed = 21)
  )
  expect_identical(attr(adj, "n_comparisons"), 21L)
  expect_equal(attr(adj, "comparison_level"), 1 - 0.05 / 21)
})

test_that("metrics is passed on", {
  d <- crossed_data()
  cell <- paste(d$race, d$sex, sep = " x ")
  # the default is that of fairness_metrics()
  expect_identical(eval(formals(intersectional_fairness)$metrics),
                   eval(formals(fairness_metrics)$metrics))
  wanted <- c("net_benefit", "npv", "tpr")
  res <- intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex,
                                 metrics = wanted,
                                 reference_group = "White x Female")
  expect_identical(unique(res$metric), c("tpr", "npv", "net_benefit"))
  direct <- fairness_metrics(
    fairness_data(d$p, d$y, cell, reference_group = "White x Female"),
    metrics = wanted
  )
  expect_identical(res, direct)
  # with intervals as well
  res_ci <- intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex,
                                    metrics = "fnr", ci = TRUE, n_boot = 50,
                                    seed = 3)
  expect_identical(unique(res_ci$metric), "fnr")
  expect_identical(
    res_ci,
    fairness_metrics(fairness_data(d$p, d$y, cell), metrics = "fnr",
                     ci = TRUE, n_boot = 50, seed = 3)
  )
  expect_error(
    intersectional_fairness(d$p, d$y, race = d$race, sex = d$sex,
                            metrics = "sensitivity"),
    "sensitivity"
  )
})
