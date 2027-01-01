# Regression tests for zero effects, one-sided solving, and input validation.

alts <- c("two.sided", "less", "greater")

test_that("power at zero effect equals sig.level", {
  expect_equal(cppwr_anova_test(f = 0, k = 4, n = 20)$power, 0.05)
  expect_equal(cppwr_f2_test(u = 5, v = 89, f2 = 0)$power, 0.05)
  expect_equal(cppwr_chisq_test(w = 0, N = 100, df = 3)$power, 0.05)
  expect_equal(cppwr_grid_anova(c(0, 0), c(3, 4), c(20, 30), sig.level = 0.01), c(0.01, 0.01))
  expect_equal(cppwr_grid_f2(5, 89, 0), 0.05)
  for (a in alts) {
    expect_equal(cppwr_2p_test(h = 0, n = 30, alternative = a)$power, 0.05)
    expect_equal(cppwr_t_test(d = 0, n = 30, alternative = a)$power, 0.05)
  }
})

test_that("noncentral-F power is continuous near zero effect", {
  p <- cppwr_grid_anova(c(0, 10^(-12:-1)), rep(4, 13), rep(20, 13))
  expect_true(all(p >= 0.05 - 1e-9 & p <= 1))
  expect_true(all(diff(p) >= -1e-9))
})

test_that("solving for the effect size matches pwr for every alternative", {
  skip_if_not_installed("pwr")
  tol <- 1e-3  # limited by pwr's uniroot tolerance (~1e-4 absolute)
  for (a in alts) {
    # 0.02 < sig.level, so one-sided effects fall on the other side of zero
    for (pw in if (a == "two.sided") 0.8 else c(0.8, 0.02)) {
      expect_equal(cppwr_2p_test(n = 100, power = pw, alternative = a)$h,
                   pwr::pwr.2p.test(n = 100, power = pw, alternative = a)$h, tolerance = tol)
      expect_equal(cppwr_2p2n_test(n1 = 100, n2 = 90, power = pw, alternative = a)$h,
                   pwr::pwr.2p2n.test(n1 = 100, n2 = 90, power = pw, alternative = a)$h, tolerance = tol)
      expect_equal(cppwr_p_test(n = 100, power = pw, alternative = a)$h,
                   pwr::pwr.p.test(n = 100, power = pw, alternative = a)$h, tolerance = tol)
      expect_equal(cppwr_norm_test(n = 100, power = pw, alternative = a)$d,
                   pwr::pwr.norm.test(n = 100, power = pw, alternative = a)$d, tolerance = tol)
      expect_equal(cppwr_r_test(n = 100, power = pw, alternative = a)$r,
                   pwr::pwr.r.test(n = 100, power = pw, alternative = a)$r, tolerance = tol)
      expect_equal(cppwr_t_test(n = 64, power = pw, alternative = a)$d,
                   pwr::pwr.t.test(n = 64, power = pw, alternative = a)$d, tolerance = tol)
      expect_equal(cppwr_t2n_test(n1 = 64, n2 = 50, power = pw, alternative = a)$d,
                   pwr::pwr.t2n.test(n1 = 64, n2 = 50, power = pw, alternative = a)$d, tolerance = tol)
    }
  }
})

test_that("solved one-sided effects round-trip to the requested power", {
  for (a in c("less", "greater")) for (n in c(5, 50, 5000)) for (pw in c(0.02, 0.05, 0.5, 0.99)) {
    d <- cppwr_t_test(n = n, power = pw, alternative = a)$d
    expect_equal(cppwr_t_test(n = n, d = d, alternative = a)$power, pw, tolerance = 1e-8)
    r <- cppwr_r_test(n = n, power = pw, alternative = a)$r
    expect_equal(cppwr_r_test(n = n, r = r, alternative = a)$power, pw, tolerance = 1e-8)
  }
  # very large effects remain reachable
  d <- cppwr_t_test(n = 2, sig.level = 0.001, power = 0.8, type = "paired", alternative = "less")$d
  expect_lt(d, -20)
})

test_that("invalid alternative and type are errors", {
  bad <- "Greater"
  expect_error(cppwr_2p_test(h = .3, n = 50, alternative = bad), "should be one of")
  expect_error(cppwr_2p2n_test(h = .3, n1 = 50, n2 = 50, alternative = bad), "should be one of")
  expect_error(cppwr_p_test(h = .3, n = 50, alternative = bad), "should be one of")
  expect_error(cppwr_norm_test(d = .3, n = 50, alternative = bad), "should be one of")
  expect_error(cppwr_r_test(r = .3, n = 50, alternative = bad), "should be one of")
  expect_error(cppwr_t_test(d = .3, n = 50, alternative = bad), "should be one of")
  expect_error(cppwr_t2n_test(d = .3, n1 = 50, n2 = 50, alternative = bad), "should be one of")
  expect_error(cppwr_grid_2p(.3, 50, alternative = bad), "should be one of")
  expect_error(cppwr_grid_2p2n(.3, 50, 50, alternative = bad), "should be one of")
  expect_error(cppwr_grid_p(.3, 50, alternative = bad), "should be one of")
  expect_error(cppwr_grid_norm(.3, 50, alternative = bad), "should be one of")
  expect_error(cppwr_grid_r(50, .3, alternative = bad), "should be one of")
  expect_error(cppwr_grid_t(.3, 50, alternative = bad), "should be one of")
  expect_error(cppwr_grid_t2n(.3, 50, 50, alternative = bad), "should be one of")
  expect_error(cppwr_grid_t(.5, 30, type = "two-sample"), "should be one of")
})

test_that("mismatched vector lengths are errors", {
  x <- c(.2, .3); m <- c(50, 60); msg <- "same length"
  expect_error(cppwr_grid_2p(x, 50), msg)
  expect_error(cppwr_grid_2p2n(x, m, 50), msg)
  expect_error(cppwr_grid_2p2n(x, 50, m), msg)
  expect_error(cppwr_grid_p(x, 50), msg)
  expect_error(cppwr_grid_norm(x, 50), msg)
  expect_error(cppwr_grid_r(m, .3), msg)
  expect_error(cppwr_grid_anova(x, 4, m), msg)
  expect_error(cppwr_grid_anova(x, c(3, 4), 50), msg)
  expect_error(cppwr_grid_chisq(x, 50, c(1, 2)), msg)
  expect_error(cppwr_grid_chisq(x, m, 1), msg)
  expect_error(cppwr_grid_f2(c(1, 2), 50, x), msg)
  expect_error(cppwr_grid_f2(c(1, 2), m, .1), msg)
  expect_error(cppwr_grid_t(x, 50), msg)
  expect_error(cppwr_grid_t2n(x, 50, m), msg)
  expect_error(cppwr_grid_t2n(x, m, 50), msg)
  expect_error(cppwr_es_w1(c(.5, .5), .2), msg)
})

test_that("every grid function equals looping its scalar test", {
  e <- c(.1, .3, .6); n <- c(20, 50, 90); n2 <- c(30, 40, 70); k <- c(2, 3, 5)
  for (a in alts) {
    expect_equal(cppwr_grid_2p(e, n, alternative = a),
                 mapply(function(x, y) cppwr_2p_test(h = x, n = y, alternative = a)$power, e, n))
    expect_equal(cppwr_grid_2p2n(e, n, n2, alternative = a),
                 mapply(function(x, y, z) cppwr_2p2n_test(h = x, n1 = y, n2 = z, alternative = a)$power, e, n, n2))
    expect_equal(cppwr_grid_p(e, n, alternative = a),
                 mapply(function(x, y) cppwr_p_test(h = x, n = y, alternative = a)$power, e, n))
    expect_equal(cppwr_grid_norm(e, n, alternative = a),
                 mapply(function(x, y) cppwr_norm_test(d = x, n = y, alternative = a)$power, e, n))
    expect_equal(cppwr_grid_r(n, e, alternative = a),
                 mapply(function(x, y) cppwr_r_test(n = x, r = y, alternative = a)$power, n, e))
    expect_equal(cppwr_grid_t2n(e, n, n2, alternative = a),
                 mapply(function(x, y, z) cppwr_t2n_test(d = x, n1 = y, n2 = z, alternative = a)$power, e, n, n2))
    for (ty in c("two.sample", "one.sample", "paired"))
      expect_equal(cppwr_grid_t(e, n, type = ty, alternative = a),
                   mapply(function(x, y) cppwr_t_test(d = x, n = y, type = ty, alternative = a)$power, e, n))
  }
  expect_equal(cppwr_grid_anova(e, k, n), mapply(function(x, y, z) cppwr_anova_test(f = x, k = y, n = z)$power, e, k, n))
  expect_equal(cppwr_grid_chisq(e, n, k), mapply(function(x, y, z) cppwr_chisq_test(w = x, N = y, df = z)$power, e, n, k))
  expect_equal(cppwr_grid_f2(k, n, e), mapply(function(x, y, z) cppwr_f2_test(u = x, v = y, f2 = z)$power, k, n, e))
})
