# Feature-for-feature comparison with pwr.

skip_if_not_installed("pwr")

pairs <- list(
  list(cppwr_2p_test,    pwr::pwr.2p.test,    "h",  list(h = .3, n = 80), TRUE),
  list(cppwr_2p2n_test,  pwr::pwr.2p2n.test,  "h",  list(h = .3, n1 = 80, n2 = 120), TRUE),
  list(cppwr_p_test,     pwr::pwr.p.test,     "h",  list(h = .3, n = 60), TRUE),
  list(cppwr_norm_test,  pwr::pwr.norm.test,  "d",  list(d = .3, n = 60), TRUE),
  list(cppwr_r_test,     pwr::pwr.r.test,     "r",  list(r = .3, n = 50), TRUE),
  list(cppwr_anova_test, pwr::pwr.anova.test, "f",  list(k = 4, n = 20, f = .28), FALSE),
  list(cppwr_chisq_test, pwr::pwr.chisq.test, "w",  list(w = .3, N = 100, df = 3), FALSE),
  list(cppwr_f2_test,    pwr::pwr.f2.test,    "f2", list(u = 5, v = 89, f2 = .1), FALSE),
  list(cppwr_t_test,     pwr::pwr.t.test,     "d",  list(d = .5, n = 30), TRUE),
  list(cppwr_t2n_test,   pwr::pwr.t2n.test,   "d",  list(d = .5, n1 = 30, n2 = 40), TRUE)
)

# Every element pwr returns, by name; cppwr adds only a class. One exception:
# pwr.r.test(alternative = "less") reports r with its sign flipped, so there r is
# compared after undoing that.
same <- function(ours, theirs, tol = 1e-8) {
  theirs <- Filter(Negate(is.null), unclass(theirs))
  ours <- unclass(ours)
  if (identical(theirs$alternative, "less") && !is.null(theirs$r)) theirs$r <- -theirs$r
  expect_setequal(names(ours), names(theirs))
  expect_equal(ours[names(theirs)], theirs, tolerance = tol)
}
alts <- function(p) if (p[[5]]) c("two.sided", "less", "greater") else NA
args <- function(a, alt) if (is.na(alt)) a else c(a, alternative = alt)

test_that("whole result objects match pwr", {
  for (p in pairs) for (alt in alts(p)) {
    a <- args(p[[4]], alt)
    same(do.call(p[[1]], a), do.call(p[[2]], a))
    a[[p[[3]]]] <- -a[[p[[3]]]]                  # negative effects
    if (p[[5]]) same(do.call(p[[1]], a), do.call(p[[2]], a))
  }
  for (ty in c("one.sample", "paired"))
    same(cppwr_t_test(d = .5, n = 30, type = ty), pwr::pwr.t.test(d = .5, n = 30, type = ty))
})

test_that("every argument can be solved for, as in pwr", {
  for (p in pairs) for (alt in alts(p)) {
    full <- p[[4]]
    if (identical(alt, "less")) full[[p[[3]]]] <- -full[[p[[3]]]]
    power <- do.call(p[[2]], args(full, alt))$power
    for (miss in c(setdiff(names(full), "df"), "sig.level")) {
      a <- full[setdiff(names(full), miss)]
      a <- args(c(a, power = power), alt)
      if (miss == "sig.level") a["sig.level"] <- list(NULL)
      got <- do.call(p[[1]], a)[[miss]]
      want <- if (miss == "sig.level") 0.05 else full[[miss]]
      expect_equal(got, want, tolerance = 1e-5, info = paste(p[[3]], alt, miss))
      # pwr cannot solve one-sided correlation tests for sig.level
      if (p[[3]] == "r" && miss == "sig.level" && alt != "two.sided") next
      expect_equal(got, suppressWarnings(do.call(p[[2]], a))[[miss]], tolerance = 2e-3, info = paste(p[[3]], alt, miss))
    }
  }
})

test_that("vector inputs match pwr, including recycling", {
  for (p in pairs) for (alt in alts(p)) {
    a <- args(lapply(p[[4]], function(v) v * c(1, 1.5, 2)), alt)
    same(do.call(p[[1]], a), do.call(p[[2]], a))
    a <- args(p[[4]], alt); a[[p[[3]]]] <- c(.1, .2, .3)
    a$sig.level <- c(.01, .05, .1)
    same(do.call(p[[1]], a), do.call(p[[2]], a))
  }
  expect_error(cppwr_t_test(d = c(.1, .2), n = c(10, 20, 30)), "incompatible lengths")
  expect_error(cppwr_t_test(d = c(.1, .2), power = .8), "single, non-missing")
  expect_equal(cppwr_t_test(d = c(.5, NA), n = 30)$power[2], NA_real_)
})

test_that("conventional effect-size labels match pwr", {
  for (p in pairs) for (size in c("small", "medium", "large")) {
    a <- p[[4]]; a[[p[[3]]]] <- size
    same(do.call(p[[1]], a), do.call(p[[2]], a))
  }
  for (test in c("p", "t", "r", "anov", "chisq", "f2")) for (size in c("small", "medium", "large")) {
    theirs <- pwr::cohen.ES(test, size)
    # pwr misdates the source: the conventions are in Cohen (1988)
    theirs$method <- sub("1982", "1988", theirs$method)
    same(cppwr_cohen_es(test, size), theirs)
  }
  expect_error(cppwr_t_test(d = "huge", n = 30), "should be one of")
})

test_that("es_h is vectorized and recycles", {
  p <- seq(0, 1, .1)
  expect_equal(cppwr_es_h(p, rev(p)), pwr::ES.h(p, rev(p)), tolerance = 1e-14)
  expect_equal(cppwr_es_h(p, .5), pwr::ES.h(p, .5), tolerance = 1e-14)
})

test_that("inputs pwr rejects are rejected", {
  bad <- list(c(n = 0), c(n1 = 1), c(n2 = 1), c(k = 1), c(N = 0), c(u = .5), c(v = .5),
              c(f = -1), c(w = -1), c(f2 = -1), c(sig.level = 1.1), c(sig.level = -.1))
  for (p in pairs) {
    for (b in bad) if (names(b) %in% c(names(p[[4]]), "sig.level")) {
      a <- p[[4]]; a[[names(b)]] <- b[[1]]
      expect_error(do.call(p[[1]], a), "must be", info = names(b))
    }
    a <- p[[4]]; a$power <- .8
    expect_error(do.call(p[[1]], a), "must be NULL")
    a <- p[[4]]; a[[p[[3]]]] <- NULL; a$power <- 1.5
    expect_error(do.call(p[[1]], a), "must be numeric in")
  }
  expect_error(cppwr_r_test(n = 3, r = .3), "at least 4")
})

test_that("sig.level of 0 and 1 give the limiting power", {
  for (p in pairs) expect_equal(do.call(p[[1]], c(p[[4]], list(sig.level = c(0, 1))))$power, c(0, 1))
})

test_that("one-sided correlation power is right for sig.level above 0.5", {
  p <- cppwr_r_test(n = 50, r = .3, sig.level = seq(.05, .95, .05), alternative = "greater")$power
  expect_true(all(diff(p) > 0))
  expect_equal(cppwr_r_test(n = 50, r = 0, sig.level = .9, alternative = "greater")$power, .9, tolerance = .01)
})

test_that("norm solves for n below 2, as in pwr", {
  expect_equal(cppwr_norm_test(d = 2.5, power = .8)$n, pwr::pwr.norm.test(d = 2.5, power = .8)$n, tolerance = 1e-4)
})

test_that("plots show the same curve as pwr", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scales")
  for (p in pairs[-8]) {
    a <- plot(do.call(p[[1]], p[[4]]))
    b <- suppressWarnings(pwr::plot.power.htest(do.call(p[[2]], p[[4]])))
    expect_s3_class(a, "ggplot")
    expect_equal(a$data$sample_size, b$data$sample_sizes)
    expect_equal(a$data$power, b$data$power, tolerance = 1e-8)
    expect_no_error(ggplot2::ggplot_build(a))
  }
  expect_error(plot(cppwr_f2_test(u = 5, v = 89, f2 = .1)), "not supported")
  expect_error(plot(cppwr_cohen_es("t", "small")), "not supported")
  expect_error(plot(cppwr_t_test(d = .5, n = c(10, 20))), "single power")
})

test_that("no base R distribution or root-finding functions are used", {
  banned <- c(outer(c("p", "q", "d", "r"), c("norm", "t", "f", "chisq"), paste0), "uniroot", "optimize", "optimise")
  ns <- asNamespace("cppwr")
  used <- unlist(lapply(ls(ns, all.names = TRUE), function(nm) {
    f <- get(nm, ns)
    if (is.function(f)) codetools::findGlobals(f, merge = FALSE)$functions
  }))
  expect_length(intersect(used, banned), 0)
})
