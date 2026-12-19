test_that("fairness_data constructs correctly", {
  fd <- fairness_data(runif(100), rbinom(100, 1, 0.3),
                      rep(c("A", "B"), 50))
  expect_s3_class(fd, "fairness_data")
  expect_equal(fd$n, 100L)
  expect_equal(length(fd$groups), 2L)
})

test_that("fairness_data rejects bad inputs", {
  expect_error(fairness_data("a", 1, "G"))
  expect_error(fairness_data(0.5, 2, "G"))
  expect_error(fairness_data(c(0.5, 0.3), 1, "G"))
})

test_that("fairness_data auto-selects reference", {
  set.seed(1)
  fd <- fairness_data(c(runif(50, 0.6, 1), runif(50, 0, 0.4)),
                      rbinom(100, 1, 0.5),
                      rep(c("High", "Low"), each = 50))
  expect_equal(fd$reference_group, "High")
})

test_that("print works", {
  fd <- fairness_data(runif(50), rbinom(50, 1, 0.3),
                      rep(c("X", "Y"), 25))
  expect_no_error(cli::cli_fmt(print(fd)))
})

test_that("scores outside [0, 1] or not finite are rejected", {
  y <- c(0L, 1L, 0L, 1L)
  g <- c("A", "A", "B", "B")
  expect_error(fairness_data(c(-0.1, 0.8, 0.3, 0.9), y, g), "between 0 and 1")
  expect_error(fairness_data(c(0.1, 0.8, 0.3, 1.2), y, g), "between 0 and 1")
  expect_error(fairness_data(c(0.1, Inf, 0.3, 0.9), y, g), "between 0 and 1")
  expect_error(fairness_data(c(0.1, NaN, 0.3, 0.9), y, g))
  expect_no_error(fairness_data(c(0, 1, 0.3, 0.9), y, g))
})

test_that("threshold is a single number in [0, 1], end points included", {
  p <- c(0.2, 1, 0.3, 0.9)
  y <- c(0L, 1L, 0L, 1L)
  g <- c("A", "A", "B", "B")
  expect_error(fairness_data(p, y, g, threshold = c(0.4, 0.6)), "threshold")
  expect_error(fairness_data(p, y, g, threshold = numeric()), "threshold")
  expect_error(fairness_data(p, y, g, threshold = 1.5), "threshold")
  expect_error(fairness_data(p, y, g, threshold = -0.1), "threshold")
  expect_error(fairness_data(p, y, g, threshold = NA_real_), "threshold")
  expect_error(fairness_data(p, y, g, threshold = Inf), "threshold")
  expect_error(fairness_data(p, y, g, threshold = "0.5"), "threshold")

  expect_equal(fairness_data(p, y, g, threshold = 0)$predicted_class,
               rep(1L, 4))
  expect_equal(fairness_data(p, y, g, threshold = 1)$predicted_class,
               c(0L, 1L, 0L, 0L))
})

test_that("labels are read by value, not by factor level order", {
  p <- c(0.1, 0.8, 0.3, 0.9)
  y <- c(0L, 1L, 0L, 1L)
  g <- c("A", "A", "B", "B")
  expected <- fairness_data(p, y, g)

  from_factor <- fairness_data(p, factor(y), g)
  expect_identical(from_factor$labels, y)
  expect_equal(from_factor$prevalence, 0.5)
  expect_identical(fairness_data(p, factor(y, levels = c(1, 0)), g)$labels, y)
  expect_identical(fairness_data(p, as.character(y), g)$labels, y)
  expect_identical(fairness_data(p, as.numeric(y), g)$labels, y)
  expect_identical(fairness_data(p, y == 1L, g)$labels, y)

  # the metrics follow: a factor gives the same table as the integers
  expect_equal(fairness_metrics(from_factor)$value,
               fairness_metrics(expected)$value)
})

test_that("labels other than 0 and 1 are rejected whatever their type", {
  p <- c(0.1, 0.8, 0.3, 0.9)
  g <- c("A", "A", "B", "B")
  expect_error(fairness_data(p, factor(c("no", "yes", "no", "yes")), g),
               "binary")
  expect_error(fairness_data(p, c("neg", "pos", "neg", "pos"), g), "binary")
  expect_error(fairness_data(p, factor(c(1, 2, 1, 2)), g), "binary")
  expect_error(fairness_data(p, c(1L, 2L, 1L, 2L), g), "binary")
  expect_error(fairness_data(p, c(0, 0.5, 1, 1), g), "binary")
})

test_that("reference_group is a single known group", {
  p <- c(0.1, 0.8, 0.3, 0.9)
  y <- c(0L, 1L, 0L, 1L)
  g <- c("A", "A", "B", "B")
  expect_error(fairness_data(p, y, g, reference_group = c("A", "B")),
               "reference_group")
  expect_error(fairness_data(p, y, g, reference_group = "C"), "not found")
  expect_equal(fairness_data(p, y, g, reference_group = "B")$reference_group,
               "B")
})

test_that("inputs of different lengths are rejected", {
  set.seed(1)
  g <- rep(c("A", "B"), 5)
  expect_error(fairness_data(runif(10), rbinom(9, 1, 0.5), g), "same length")
  expect_error(fairness_data(runif(10), rbinom(10, 1, 0.5), g[-1]),
               "same length")
})

test_that("a missing group is rejected, also as an NA factor level", {
  set.seed(1)
  p <- runif(12)
  y <- rep(0:1, 6)
  g <- c(rep("A", 5), rep("B", 5), NA, NA)
  expect_error(fairness_data(p, y, g), "NA values")
  # addNA() makes NA a level, so is.na() is FALSE for these records
  g_level <- addNA(factor(g))
  expect_false(anyNA(g_level))
  expect_error(fairness_data(p, y, g_level), "NA values")
  # as.character(NaN) is "NaN", so a numeric code needs is.na() as well
  g_code <- c(rep(1, 5), rep(2, 5), NaN, NaN)
  expect_error(fairness_data(p, y, g_code), "NA values")
})

test_that("empty group names are rejected", {
  set.seed(2)
  p <- runif(40)
  y <- rbinom(40, 1, 0.4)
  g <- rep(c("", "B"), each = 20)
  expect_error(fairness_data(p, y, g), "empty")
  expect_error(fairness_data(p, y, factor(g)), "empty")
})

