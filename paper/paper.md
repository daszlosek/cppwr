---
title: 'cppwr: Statistical power analysis in C++ for R'
tags:
  - R
  - C++
  - statistical power
  - sample size
  - study design
authors:
  - name: Donald Szlosek
    orcid: 0000-0001-8096-7366
    email: dszlose1@jh.edu
    corresponding: true
    affiliation: 1
affiliations:
  - index: 1
    name: "Applied and Computational Mathematics, Whiting School of Engineering, Johns Hopkins University, United States"
date: 1 January 2027
bibliography: paper.bib
---

# Summary

Before running a study, researchers need to know how many participants or samples to collect. Too few, and a real effect is likely to be missed; too many, and time and money are wasted. Power analysis answers this by linking four quantities: the size of the effect, the sample size, the false-positive rate and the power, which is the chance of detecting the effect if it is real. Given any three, the fourth can be calculated.

`cppwr` is an R package that does these calculations for common tests of means, proportions, correlations, contingency tables, analysis of variance and linear models. It provides a counterpart to every function in the widely used `pwr` package [@champely2020], with all of the statistical computation written in C++. It also adds McNemar's test for paired proportions [@mcnemar1947; @connor1987], which `pwr` does not include.

# Statement of need

Low statistical power makes real effects easy to miss and published effects less reliable [@button2013]. Sample size calculations are therefore a routine part of designing studies, and many follow the methods set out by @cohen1988. `cppwr` is written for applied statisticians and researchers who do these calculations in R, and it addresses three needs.

First, studies are rarely planned around one set of assumptions. Planning often means solving for the sample size again and again across plausible effect sizes and power targets, one call at a time. Second, results should be checkable. `cppwr` shares no numerical code with R's own distribution functions, so it gives an independent check on sample sizes calculated with `pwr`. Third, paired binary outcomes, such as two diagnostic tests applied to the same patients, need McNemar's test, which `pwr` users must currently find elsewhere.

# State of the field

In R, `pwr` [@champely2020] covers the tests in @cohen1988. `WebPower` [@zhang2018] and `pwrss` [@bulus2022] cover a wider range of models, and `MESS` [@ekstrom2012] includes power for paired proportions. `Superpower` [@lakens2021] and `simr` [@green2016] estimate power by simulation for factorial designs and mixed models. Outside R, G\*Power [@faul2007; @faul2009] is a widely used desktop program.

`cppwr` does not try to cover more designs than these tools. It is a separate package rather than a contribution to `pwr` because its purpose is a second implementation with its own numerical code. Replacing the calculations inside `pwr` would remove the code it is meant to be compared with, and would add a compiled dependency to a package that is written entirely in R. The argument names and result objects follow `pwr`, so existing scripts need few changes.

# Software design

**One calculation, several entry points.** Each test has a single C++ function that computes power. The functions that solve for an unknown and the `cppwr_grid_*` functions that evaluate many scenarios both call it, so they cannot drift apart. R code only checks inputs and formats results, connected through `Rcpp` [@eddelbuettel2011].

**Independent distributions.** All distributions and quantiles come from Boost.Math, through the `BH` package [@eddelbuettel2013], and never from R. This is what makes the comparison with `pwr` informative.

**Speed without changing results.** Our first version was slower than vectorized `pwr` for most tests. Three changes reversed this. Boost's default of carrying out double calculations in extended precision was turned off, as it did not bring results any closer to `pwr`. Critical values are remembered, because scenarios in a grid usually share significance levels and degrees of freedom. Two-sided *t* tests use one noncentral *F* calculation in place of two noncentral *t* calculations, since the square of a noncentral *t* variable follows a noncentral *F* distribution. Across 20,000 deliberately extreme scenarios per test, power changed by less than $2 \times 10^{-12}$.

**Tighter root finding.** Solving for a sample size means finding where the power curve crosses its target. `pwr` uses R's `uniroot` with its default tolerance. `cppwr` uses Algorithm 748 [@alefeld1995], run to near machine precision, and widens the search range when needed.

**Deliberate differences.** Matching `pwr` was the goal except where it appeared to be wrong. For the correlation test with `alternative = "less"`, `pwr` 1.3-0 reports the correlation with its sign reversed. Its one-sided power for that test is also incorrect for significance levels above 0.5, which are rarely used in practice. `cppwr` corrects both.

# Comparison with pwr

We compared `cppwr` 0.1.0 with `pwr` 1.3-0 in R 4.5.1 on a Windows laptop (Intel Core Ultra 9 288V). For each of the ten tests we drew 10,000 random scenarios covering small to large effects and sample sizes from 5 to 500, at a 5% significance level. For the eight tests with one sample size, we also solved for it in 1,000 random scenarios with target power between 0.50 and 0.99.

**Agreement.** Across all tests and, where available, all three alternative hypotheses, the largest difference in power was $9.8 \times 10^{-10}$. Both packages solved all 8,000 sample size problems. Putting each unrounded answer back into `pwr`'s own power function missed the target by up to $3.7 \times 10^{-6}$ for `pwr` and $8.6 \times 10^{-10}$ for `cppwr`. The whole-number sample sizes were the same every time, so the extra precision rarely matters in practice.

**Speed of power calculations.** We timed the `cppwr` grid functions against `pwr` called once per scenario in a loop, and against `pwr` given all scenarios in one vector call. Because timings vary between runs, we repeated everything in 10 separate R sessions, each with new random scenarios and a random test order. We calculated the speedup within each session and report the median and full range across sessions. Each timing used a new significance level close to 5%, so that `cppwr` could not reuse critical values from an earlier run. \autoref{tab:results} and \autoref{fig:time} show the results for 10,000 scenarios.

: Speedup of the cppwr grid functions over pwr for 10,000 power calculations: median (range) over 10 R sessions and the tests in each row. Values above 1x mean cppwr is faster. Times are medians. \label{tab:results}

| Tests (pwr names) | Speedup vs looping pwr | Speedup vs one vector call to pwr | pwr loop (ms) | pwr vector (ms) | cppwr (ms) |
|:------------------|---------------:|----------------:|------:|------:|------:|
| 2p, 2p2n, p, norm | 137x (124–151) | 1.6x (1.5–1.8) | 217 | 2.6 | 1.6 |
| chisq             | 80x (75–84)    | 24x (23–25)    | 250 | 76  | 3.2 |
| r                 | 64x (57–68)    | 2.7x (2.5–2.9) | 233 | 9.8 | 3.7 |
| t, t2n            | 46x (41–54)    | 3.4x (3.3–3.8) | 266 | 20  | 5.8 |
| anova             | 35x (33–38)    | 5.7x (5.3–5.9) | 212 | 34 | 6.1 |
| f2                | 18x (17–19)    | 2.9x (2.8–3.0) | 210 | 34 | 12 |

![Time for 10,000 power calculations in pwr and cppwr, with pwr called in a loop (A) or given all scenarios in one vector call (B). Bars are medians and lines show the full range over 10 R sessions. The cppwr times are the same in both panels, which use different scales.\label{fig:time}](performance.png){ width=100% }

`cppwr` was typically 18 to 137 times faster than a loop. Much of that comes from avoiding repeated function calls, which `pwr` users can also do by passing vectors. Against a vector call, `cppwr` was typically 1.6 to 24 times faster. It was faster for every test in every session, at every size from 1 to 100,000 scenarios (\autoref{fig:speed}).

These gains depend partly on scenarios sharing critical values. When every row had its own significance level, so that none could be reused, the speedup over a vector call fell to about 1.1 times for correlations (range 1.05 to 1.2), 1.7 to 2.2 times for the other tests and 11 times for the chi-squared test. One-sided *t* tests, which cannot use the noncentral *F* shortcut, were 1.3 times faster (range 1.2 to 1.4). In absolute terms, both packages evaluated 10,000 scenarios in under 0.1 seconds when vectorized, so the difference matters mainly for very large grids.

![Speedup of the cppwr grid functions over pwr, by number of scenarios. Points are medians and bars show the full range over 10 R sessions. Values above 1x (dashed line) mean cppwr is faster. Loops were timed up to 10,000 scenarios.\label{fig:speed}](speedup.png){ width=100% }

**Speed of sample size calculations.** Here neither package is vectorized, so each scenario needs its own call. `cppwr` was faster for all eight tests in every session. Typical speedups were 6.6 to 8.7 times for proportions, the normal mean, correlations and chi-squared tests, and 2.7 to 4.6 times for linear models, analysis of variance and *t* tests. Across all tests and sessions they ranged from 2.5 to 9.4 times.

**McNemar's test.** With no `pwr` function to compare against, we simulated 20,000 datasets for each of 33 scenarios with 50 to 200 pairs. The calculated power differed from the simulated power by 0.015 on average and by 0.052 at most. The largest gap was at 50 pairs, where the normal approximation understated power (0.79 calculated, 0.84 simulated).

# Research impact statement

**[TODO: JOSS requires evidence that the software is already used in research. List the studies, analyses, preprints or groups that have used cppwr, including your own.]**

The comparison above can be rerun from one notebook in the repository, `paper/020_cppwr-vs-pwr-comparison.Rmd`, and its results are stored with this paper. The package's automated tests also check its results against `pwr` and against worked examples in @cohen1988.

# AI usage disclosure

The author wrote the original code. Early C++ versions of the effect size for proportions and of McNemar's test were written in 2018 and 2019. Prototypes and tests were developed on and off from 2020 to 2025, and the first full version of the package, covering all ten `pwr` tests, was completed in July 2026.

Starting in late December 2026, Claude Opus 5.6 (Anthropic), used through Claude Code, assisted with the project. It was used to fix errors in the C++ and R code, make the C++ faster, add the remaining `pwr` functions and McNemar's test to the package, write tests and documentation, check citations, write and run the comparison above, and draft this paper. AI-assisted code was checked with the automated tests, the comparison with `pwr`, published worked examples and simulation. **[TODO: once it is true, state that the author reviewed, edited and validated all AI-assisted material and made the core design decisions.]**

# Acknowledgements

We thank Stephane Champely and contributors for `pwr`, on which the interface of this package is based. We also thank Jacob Cohen for his amazing book [@cohen1988], which set out many of the methods used here. **[TODO: state funding, or that there was none, and any conflicts of interest.]**

# References
