# Reference formulas from notebook 007 (Connor 1987), in base R.
ref_n <- function(p10, p01, alpha, power) {
  phi <- p10 + p01; delta <- p10 - p01
  ((qnorm(1 - alpha/2) * sqrt(phi) + qnorm(power) * sqrt(phi - delta^2)) / delta)^2
}
ref_power <- function(p10, p01, n, alpha) {
  phi <- p10 + p01; delta <- p10 - p01; q <- qnorm(1 - alpha/2) * sqrt(phi)
  pnorm((delta * sqrt(n) - q) / sqrt(phi - delta^2)) + pnorm((-delta * sqrt(n) - q) / sqrt(phi - delta^2))
}

test_that("power and n match the reference formulas", {
  g <- expand.grid(p10 = c(.05, .2, .4), p01 = c(.1, .3, .5), n = c(20, 100, 500), a = c(.01, .05))
  p <- cppwr_mcnemar_test(g$p10, g$p01, g$n, sig.level = g$a)$power
  expect_equal(p, ref_power(g$p10, g$p01, g$n, g$a), tolerance = 1e-12)
  expect_equal(cppwr_grid_mcnemar(g$p10, g$p01, g$n, g$a), p)
  expect_equal(cppwr_mcnemar_test(.2, .3, power = .9)$n, ref_n(.2, .3, .05, .9), tolerance = 1e-6)
  expect_equal(cppwr_mcnemar_test(.05, .15, power = .8, sig.level = .01)$n, ref_n(.05, .15, .01, .8), tolerance = 1e-6)
})

test_that("solving round-trips for every alternative", {
  for (a in c("two.sided", "less", "greater")) {
    p <- if (a == "less") c(.1, .2) else c(.2, .1)
    pw <- cppwr_mcnemar_test(p[1], p[2], n = 150, alternative = a)$power
    expect_equal(cppwr_mcnemar_test(p[1], p[2], power = pw, alternative = a)$n, 150, tolerance = 1e-8)
    expect_equal(cppwr_mcnemar_test(p[1], p[2], n = 150, power = pw, sig.level = NULL, alternative = a)$sig.level, .05, tolerance = 1e-8)
  }
})

test_that("limits and symmetry hold", {
  for (a in c("two.sided", "less", "greater"))
    expect_equal(cppwr_mcnemar_test(.2, .2, n = 100, alternative = a)$power, .05)
  expect_equal(cppwr_mcnemar_test(.2, .1, n = 100)$power, cppwr_mcnemar_test(.1, .2, n = 100)$power)
  expect_equal(cppwr_mcnemar_test(.2, .1, n = 100, alternative = "greater")$power,
               cppwr_mcnemar_test(.1, .2, n = 100, alternative = "less")$power)
  expect_equal(cppwr_mcnemar_test(1, 0, n = 100)$power, 1)
  expect_equal(cppwr_mcnemar_test(.2, .1, n = 100, sig.level = c(0, 1))$power, c(0, 1))
  expect_equal(cppwr_mcnemar_test(c(.2, NA), .1, n = 100)$power[2], NA_real_)
})

test_that("invalid input is rejected", {
  expect_error(cppwr_mcnemar_test(.2, n = 100), "both be supplied")
  expect_error(cppwr_mcnemar_test(.6, .5, n = 100), "at most 1")
  expect_error(cppwr_mcnemar_test(0, 0, n = 100), "greater than 0")
  expect_error(cppwr_mcnemar_test(-.1, .3, n = 100), "numeric in")
  expect_error(cppwr_mcnemar_test(.2, .2, power = .8), "must differ")
  expect_error(cppwr_mcnemar_test(.2, .3, n = 0), "at least 1")
  expect_error(cppwr_mcnemar_test(.2, .3), "must be NULL")
  expect_error(cppwr_mcnemar_test(.2, .3, n = 100, alternative = "Greater"), "should be one of")
  expect_error(cppwr_grid_mcnemar(c(.1, .2), c(.2, .3), 100), "same length")
})

test_that("plotting works", {
  skip_if_not_installed("ggplot2")
  p <- plot(cppwr_mcnemar_test(.2, .3, power = .9))
  expect_equal(p$data$power, ref_power(.2, .3, p$data$sample_size, .05), tolerance = 1e-12)
  expect_no_error(ggplot2::ggplot_build(p))
})
