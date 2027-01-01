# Worked examples in Cohen (1988), read from his printed tables to two decimals.
# Tolerance is half a printed unit plus his stated table error of one unit.
test_that("Cohen's worked examples are reproduced", {
  near <- function(x, cohen) expect_lt(abs(x - cohen), 0.016)
  near(cppwr_t_test(d = .5, n = 30)$power, .47)                          # 2.1, p. 40
  near(cppwr_r_test(r = .3, n = 50)$power, .57)                          # 3.1, p. 96
  near(cppwr_2p_test(h = .3, n = 80, alternative = "greater")$power, .60) # 6.1, p. 198
  near(cppwr_p_test(h = .2, n = 60)$power, .34)                          # 6.5, p. 203
  w <- cppwr_es_w1(rep(.25, 4), c(.375, rep(.625 / 3, 3)))
  expect_equal(round(w, 3), .289)
  # Table 7.2.1
  expect_equal(round(cppwr_es_w2(rbind(c(.22, .35, .03), c(.23, .10, .07))), 3), .346)
  near(cppwr_chisq_test(w = w, N = 100, df = 3)$power, .67)              # 7.1, p. 249
  near(cppwr_anova_test(k = 4, n = 20, f = .28)$power, .53)              # 8.1, p. 357
  near(cppwr_f2_test(u = 5, v = 89, f2 = .1 / .9)$power, .67)            # 9.1, p. 424
  expect_equal(ceiling(cppwr_t_test(d = .2, power = .95)$n), 651)        # 2.9, p. 58
  expect_equal(ceiling(cppwr_r_test(r = .3, power = .8)$n), 85)          # 3.4, p. 100
})
