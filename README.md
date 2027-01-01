# cppwr

A C++/Boost.Math reimplementation of the [`pwr`](https://cran.r-project.org/package=pwr)
power-analysis package. Every `pwr` function has a counterpart here, and every
distribution, quantile and root is computed in C++: no `pnorm`, `qt`, `pf` or
`uniroot`. R only checks the inputs and builds the result.

## Install

This is a compiled package. It needs a C++ toolchain plus the `Rcpp` and `BH`
(Boost headers) packages. From the package root:

```r
install.packages(c("Rcpp", "BH"))   # if needed
source("build.R")                   # glue code -> help pages -> vignette -> install
```

`build.R` runs `Rcpp::compileAttributes()` first — this generates
`src/RcppExports.cpp` and `R/RcppExports.R` from the `// [[Rcpp::export]]`
attributes and is **required** before the package will install. If you edit any
C++ signatures, re-run it.

Then `vignette("cppwr")` introduces the package.

## Scalar tests (match pwr, solve any one argument)

Leave exactly one argument `NULL` to solve for it, exactly like `pwr`:

```r
library(cppwr)
cppwr_t_test(d = 0.5, power = 0.8, type = "two.sample")  # solves n
cppwr_anova_test(f = 0.28, k = 4, n = 20)                # forward power
cppwr_r_test(r = 0.3, power = 0.8)                       # solves n
```

| cppwr | pwr |
|---|---|
| `cppwr_2p_test`   | `pwr.2p.test`   |
| `cppwr_2p2n_test` | `pwr.2p2n.test` |
| `cppwr_p_test`    | `pwr.p.test`    |
| `cppwr_norm_test` | `pwr.norm.test` |
| `cppwr_r_test`    | `pwr.r.test`    |
| `cppwr_anova_test`| `pwr.anova.test`|
| `cppwr_chisq_test`| `pwr.chisq.test`|
| `cppwr_f2_test`   | `pwr.f2.test`   |
| `cppwr_t_test`    | `pwr.t.test`    |
| `cppwr_t2n_test`  | `pwr.t2n.test`  |
| `cppwr_es_h/_w1/_w2`, `cppwr_cohen_es` | `ES.h/ES.w1/ES.w2`, `cohen.ES` |
| `plot()` on any result except `cppwr_f2_test` | `plot()` (same restriction) |

One extra that `pwr` does not have: `cppwr_mcnemar_test(p10, p01, n)` gives power or
sample size for McNemar's test on paired proportions (Connor 1987).

As in `pwr`:

* inputs can be vectors when computing power: `cppwr_t_test(d = 0.5, n = 10:50)$power`
* effect sizes can be `"small"`, `"medium"` or `"large"`
* `plot(cppwr_t_test(d = 0.5, power = 0.8))` draws the power curve

## Grid functions

The `cppwr_grid_*` functions return a plain vector of powers for equal-length
inputs, in one C++ loop. `pwr` also accepts vectors, so the fair comparison is a
vector call, not a loop over `pwr`. Against that, for 10,000 two-sided scenarios,
`cppwr` is about 24 times faster for chi-squared, 3 to 6 times for t tests,
correlation, ANOVA and linear models, and 1.6 times for proportions and the normal
mean (medians over 10 R sessions). The gain is smaller when every row has a
different `sig.level`, and for one-sided t tests.

```r
grid  <- expand.grid(h = seq(.05, .95, len = 300), n = 2:301)
power <- cppwr_grid_2p(grid$h, grid$n, sig.level = 0.05)
```

These use the same C++ code as the test functions, so the results are identical.

## Notes

* No `R::` distribution calls and no callbacks into R: all distributions come
  from Boost.Math (`LinkingTo: BH`).
* Power matches `pwr` to about 1e-9 for `anova` and `f2`, and to 1e-11 or better for
  the rest. Solved values can differ around the fourth or fifth digit because
  `uniroot` in `pwr` stops earlier than the C++ solver.
* Two deliberate differences in the correlation test, where `pwr` has bugs: with
  `alternative = "less"` it reports `r` with the wrong sign, and its one-sided power
  is wrong for `sig.level` above 0.5 (so it cannot solve for `sig.level`).
* Results have class `cppwr_htest` on top of `power.htest`, so loading `pwr` at
  the same time does not change how they plot.

## References

The package follows Cohen J (1988), *Statistical Power Analysis for the Behavioral
Sciences*, 2nd ed., and reimplements Champely S (2020),
[*pwr: Basic Functions for Power Analysis*](https://doi.org/10.32614/CRAN.package.pwr).
Each test's help page cites the original papers behind its method, and the vignette
has the full list.
