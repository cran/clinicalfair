plot_fd <- function() {
  fairness_data(
    predictions = c(0.9, 0.7, 0.6, 0.2, 0.8, 0.4, 0.3, 0.1),
    labels = c(1L, 0L, 1L, 0L, 1L, 1L, 0L, 0L),
    protected_attr = rep(c("A", "B"), each = 4)
  )
}

test_that("disparity is the one plot type autoplot() offers", {
  # "roc" and "calibration" used to be among the documented choices
  # although both only stopped with an error
  expect_identical(formals(autoplot.fairness_metrics)$type, "disparity")
  fm <- fairness_metrics(plot_fd())
  expect_s3_class(autoplot(fm), "ggplot")
  expect_equal(autoplot(fm, type = "disparity")$data, autoplot(fm)$data)
})

test_that("type is matched as match.arg() matched it in 0.1.1", {
  fm <- fairness_metrics(plot_fd())
  want <- autoplot(fm)$data
  expect_equal(autoplot(fm, type = NULL)$data, want)
  expect_equal(autoplot(fm, type = "dis")$data, want)
  expect_equal(autoplot(fm, type = "d")$data, want)
  # the default of 0.1.1, passed on by a caller that copied it
  old_default <- c("disparity", "roc", "calibration")
  expect_equal(autoplot(fm, type = old_default)$data, want)
  expect_error(autoplot(fm, type = "r"), "plot_roc")
  expect_error(autoplot(fm, type = "cal"), "plot_calibration")
})

test_that("the bars are the values of the metrics object", {
  fm <- fairness_metrics(plot_fd())
  p <- autoplot(fm)
  expect_identical(p$data$group, fm$group)
  expect_identical(p$data$metric, fm$metric)
  expect_identical(p$data$value, fm$value)
  built <- ggplot2::ggplot_build(p)
  # one bar and one label per value; the label is the value at 3 decimals
  expect_identical(nrow(built$data[[1]]), nrow(fm))
  expect_setequal(built$data[[2]]$label, sprintf("%.3f", fm$value))
  expect_match(p$labels$caption, paste("Reference group:",
                                       attr(fm, "reference_group")))
})

test_that("curve types are an error that names the function to use", {
  fm <- fairness_metrics(plot_fd())
  expect_error(autoplot(fm, type = "roc"), "plot_roc")
  expect_error(autoplot(fm, type = "roc"), "fairness_data")
  expect_error(autoplot(fm, type = "calibration"), "plot_calibration")
  # the two functions named do draw these curves from the records
  expect_s3_class(plot_roc(plot_fd()), "ggplot")
  expect_s3_class(suppressMessages(plot_calibration(plot_fd(), n_bins = 2L)),
                  "ggplot")
})

test_that("any other type is an error that names the one available", {
  fm <- fairness_metrics(plot_fd())
  expect_error(autoplot(fm, type = "bars"), "disparity")
  expect_error(autoplot(fm, type = "bars"), "Not a plot type: .*bars")
  expect_error(autoplot(fm, type = "Disparity"), "Not a plot type")
  expect_error(autoplot(fm, type = ""), "disparity")
  expect_error(autoplot(fm, type = c("disparity", "roc")), "disparity")
  expect_error(autoplot(fm, type = c("disparity", "roc")),
               "Not a plot type: .*disparity.*roc")
  expect_error(autoplot(fm, type = NA_character_), "disparity")
  expect_error(autoplot(fm, type = 1), "Not a plot type: .*1")
  expect_error(autoplot(fm, type = character()), "empty character vector")
  expect_error(autoplot(fm, type = list("disparity")), "a list")
  # the error is reported for autoplot(), not for a helper
  err <- tryCatch(autoplot(fm, type = "bars"), error = function(e) e)
  expect_match(deparse(conditionCall(err))[1], "autoplot")
})
