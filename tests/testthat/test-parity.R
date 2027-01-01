# Parity with pwr. Skipped automatically if pwr is not installed.

skip_if_not_installed("pwr")

tol <- 1e-6  # noncentral-F cases match to ~1e-9; normal-based to ~1e-14

test_that("forward power matches pwr", {
  expect_equal(cppwr_2p_test(h = pwr::ES.h(.5,.3), n = 80)$power,
               pwr::pwr.2p.test(h = pwr::ES.h(.5,.3), n = 80)$power, tolerance = tol)
  expect_equal(cppwr_p_test(h = .2, n = 100)$power,
               pwr::pwr.p.test(h = .2, n = 100)$power, tolerance = tol)
  expect_equal(cppwr_anova_test(f = .28, k = 4, n = 20)$power,
               pwr::pwr.anova.test(f = .28, k = 4, n = 20)$power, tolerance = tol)
  expect_equal(cppwr_chisq_test(w = .289, N = 100, df = 3)$power,
               pwr::pwr.chisq.test(w = .289, N = 100, df = 3)$power, tolerance = tol)
  expect_equal(cppwr_f2_test(u = 5, v = 89, f2 = .1)$power,
               pwr::pwr.f2.test(u = 5, v = 89, f2 = .1)$power, tolerance = tol)
  expect_equal(cppwr_t_test(d = .5, n = 30)$power,
               pwr::pwr.t.test(d = .5, n = 30)$power, tolerance = tol)
  expect_equal(cppwr_t2n_test(d = .6, n1 = 30, n2 = 40)$power,
               pwr::pwr.t2n.test(d = .6, n1 = 30, n2 = 40)$power, tolerance = tol)
  expect_equal(cppwr_r_test(n = 50, r = .3)$power,
               pwr::pwr.r.test(n = 50, r = .3)$power, tolerance = tol)
})

test_that("solving for n matches pwr", {
  expect_equal(cppwr_t_test(d = .5, power = .8)$n,
               pwr::pwr.t.test(d = .5, power = .8)$n, tolerance = tol)
  expect_equal(cppwr_anova_test(f = .28, k = 4, power = .8)$n,
               pwr::pwr.anova.test(f = .28, k = 4, power = .8)$n, tolerance = tol)
  expect_equal(cppwr_r_test(r = .3, power = .8)$n,
               pwr::pwr.r.test(r = .3, power = .8)$n, tolerance = tol)
})

test_that("effect sizes match pwr", {
  expect_equal(cppwr_es_h(.5,.3), pwr::ES.h(.5,.3), tolerance = 1e-12)
  expect_equal(cppwr_es_w2(prop.table(matrix(1:4,2))),
               pwr::ES.w2(prop.table(matrix(1:4,2))), tolerance = 1e-12)
})

test_that("grid equals looping the scalar form", {
  h <- runif(1000, .1, .9); n <- sample(20:200, 1000, TRUE)
  g <- cppwr_grid_2p(h, n, .05, "two.sided")
  s <- mapply(function(hi,ni) cppwr_2p_test(h = hi, n = ni)$power, h, n)
  expect_equal(g, s, tolerance = 1e-12)
})
