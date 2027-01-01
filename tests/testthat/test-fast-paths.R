# The shortcuts in cppwr.cpp (remembered critical values, one noncentral F call for
# a two-sided t test) must not change any result.

test_that("two-sided t power equals the sum of its two one-sided tails", {
  s <- expand.grid(d = c(-2, -0.5, 0, 1e-8, 0.01, 0.3, 1.5), n = c(2.5, 5, 30, 400),
                   sig = c(1e-8, 0.01, 0.05, 0.5))
  two  <- cppwr_grid_t(s$d, s$n, s$sig)
  tail <- function(alt) cppwr_grid_t(s$d, s$n, s$sig / 2, alternative = alt)
  expect_equal(two, tail("less") + tail("greater"), tolerance = 1e-11)
  two  <- cppwr_grid_t2n(s$d, s$n, 2 * s$n, s$sig)
  tail <- function(alt) cppwr_grid_t2n(s$d, s$n, 2 * s$n, s$sig / 2, alternative = alt)
  expect_equal(two, tail("less") + tail("greater"), tolerance = 1e-11)
})

test_that("two-sided t power matches stats::pt", {
  s <- expand.grid(d = c(0.05, 0.4, 1), n = c(5, 40, 300), sig = c(0.001, 0.05, 0.2))
  nu <- 2 * (s$n - 1); ncp <- s$d * sqrt(s$n / 2); q <- qt(s$sig / 2, nu, lower.tail = FALSE)
  expect_equal(cppwr_grid_t(s$d, s$n, s$sig),
               pt(q, nu, ncp, lower.tail = FALSE) + pt(-q, nu, ncp), tolerance = 1e-9)
})

test_that("a grid gives the same answer as each row alone, whatever came before", {
  set.seed(1)
  N <- 5000   # more distinct critical values than are remembered at once
  n <- runif(N, 5, 500); k <- sample(2:9, N, TRUE); sig <- runif(N, 0.001, 0.3)
  e <- runif(N, 0.05, 1); i <- sample(N, 50)
  grids <- list(
    function(i) cppwr_grid_2p(e[i], n[i], sig[i]),
    function(i) cppwr_grid_r(n[i], e[i] / 2, sig[i]),
    function(i) cppwr_grid_anova(e[i], k[i], n[i], sig[i]),
    function(i) cppwr_grid_chisq(e[i], n[i], k[i], sig[i]),
    function(i) cppwr_grid_f2(k[i], n[i], e[i], sig[i]),
    function(i) cppwr_grid_t(e[i], n[i], sig[i]))
  for (g in grids) {
    all_rows <- g(seq_len(N))
    expect_identical(vapply(i, g, numeric(1)), all_rows[i])
    expect_identical(g(rev(seq_len(N))), rev(all_rows))
  }
})
