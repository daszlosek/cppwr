# cppwr 0.1.0

* Every test, effect-size and plotting function in `pwr` has a counterpart, with all
  distributions, quantiles and roots computed in C++.
* `cppwr_mcnemar_test()` gives power and sample size for McNemar's test.
* `cppwr_grid_*()` functions evaluate many scenarios in one compiled loop, faster than
  a vector call to `pwr` for every test.
* Help pages cite the original source of each method, and `vignette("cppwr")`
  introduces the package.
