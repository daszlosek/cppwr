# Vectorized power-grid functions. Each evaluates the whole parameter surface in
# a single compiled C++ loop (one boundary crossing), reusing the exact same
# cores as the scalar tests, so results are identical to looping the scalar form.

#' Grid power for two proportions (equal n)
#' @param h,n Equal-length numeric vectors of effect size and sample size.
#' @param sig.level Significance level: one value, or one per row.
#' @param alternative "two.sided", "less", or "greater".
#' @return Numeric vector of power values.
#' @seealso \code{\link{cppwr_2p_test}} for the method and references.
#' @export
cppwr_grid_2p <- function(h,n,sig.level=0.05,alternative="two.sided")
  grid_2p(as.numeric(h),as.numeric(n),.check_prob(sig.level,"sig.level"),.match_alt(alternative))

#' Grid power for two proportions (unequal n)
#' @param h,n1,n2 Equal-length numeric vectors.
#' @inheritParams cppwr_grid_2p
#' @seealso \code{\link{cppwr_2p2n_test}} for the method and references.
#' @export
cppwr_grid_2p2n <- function(h,n1,n2,sig.level=0.05,alternative="two.sided")
  grid_2p2n(as.numeric(h),as.numeric(n1),as.numeric(n2),.check_prob(sig.level,"sig.level"),.match_alt(alternative))

#' Grid power for one proportion
#' @inheritParams cppwr_grid_2p
#' @seealso \code{\link{cppwr_p_test}} for the method and references.
#' @export
cppwr_grid_p <- function(h,n,sig.level=0.05,alternative="two.sided")
  grid_p(as.numeric(h),as.numeric(n),.check_prob(sig.level,"sig.level"),.match_alt(alternative))

#' Grid power for a normal mean
#' @param d,n Equal-length numeric vectors.
#' @inheritParams cppwr_grid_2p
#' @seealso \code{\link{cppwr_norm_test}} for the method and references.
#' @export
cppwr_grid_norm <- function(d,n,sig.level=0.05,alternative="two.sided")
  grid_norm(as.numeric(d),as.numeric(n),.check_prob(sig.level,"sig.level"),.match_alt(alternative))

#' Grid power for a correlation
#' @param n,r Equal-length numeric vectors.
#' @inheritParams cppwr_grid_2p
#' @seealso \code{\link{cppwr_r_test}} for the method and references.
#' @export
cppwr_grid_r <- function(n,r,sig.level=0.05,alternative="two.sided")
  grid_r(as.numeric(n),as.numeric(r),.check_prob(sig.level,"sig.level"),.match_alt(alternative))

#' Grid power for balanced one-way ANOVA
#' @param f,k,n Equal-length numeric vectors.
#' @param sig.level Significance level: one value, or one per row.
#' @return Numeric vector of power values.
#' @seealso \code{\link{cppwr_anova_test}} for the method and references.
#' @export
cppwr_grid_anova <- function(f,k,n,sig.level=0.05)
  grid_anova(as.numeric(f),as.numeric(k),as.numeric(n),.check_prob(sig.level,"sig.level"))

#' Grid power for chi-squared
#' @param w,N,df Equal-length numeric vectors.
#' @inheritParams cppwr_grid_anova
#' @seealso \code{\link{cppwr_chisq_test}} for the method and references.
#' @export
cppwr_grid_chisq <- function(w,N,df,sig.level=0.05)
  grid_chisq(as.numeric(w),as.numeric(N),as.numeric(df),.check_prob(sig.level,"sig.level"))

#' Grid power for the general linear model (f2)
#' @param u,v,f2 Equal-length numeric vectors.
#' @inheritParams cppwr_grid_anova
#' @seealso \code{\link{cppwr_f2_test}} for the method and references.
#' @export
cppwr_grid_f2 <- function(u,v,f2,sig.level=0.05)
  grid_f2(as.numeric(u),as.numeric(v),as.numeric(f2),.check_prob(sig.level,"sig.level"))

#' Grid power for a t-test
#' @param d,n Equal-length numeric vectors.
#' @param type "two.sample", "one.sample", or "paired".
#' @inheritParams cppwr_grid_2p
#' @seealso \code{\link{cppwr_t_test}} for the method and references.
#' @export
cppwr_grid_t <- function(d,n,sig.level=0.05,type="two.sample",alternative="two.sided")
  grid_t(as.numeric(d),as.numeric(n),.check_prob(sig.level,"sig.level"),.match_type(type),.match_alt(alternative))

#' Grid power for a two-sample t-test with unequal n
#' @param d,n1,n2 Equal-length numeric vectors.
#' @inheritParams cppwr_grid_2p
#' @seealso \code{\link{cppwr_t2n_test}} for the method and references.
#' @export
cppwr_grid_t2n <- function(d,n1,n2,sig.level=0.05,alternative="two.sided")
  grid_t2n(as.numeric(d),as.numeric(n1),as.numeric(n2),.check_prob(sig.level,"sig.level"),.match_alt(alternative))
