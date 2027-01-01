# The ten pwr power tests. Exactly one argument is NULL and is computed in C++:
# power directly (vectorized), anything else by TOMS-748 root finding.

#' Power for two proportions (equal n)
#'
#' Equivalent to \code{pwr::pwr.2p.test}.
#' @param h Effect size (see \code{cppwr_es_h}), or "small", "medium" or "large".
#' @param n Number of observations per group.
#' @param sig.level Significance level.
#' @param power Power.
#' @param alternative "two.sided", "less", or "greater".
#' @return Object of class \code{power.htest}.
#' @details Leave exactly one of the numeric arguments \code{NULL} to compute it;
#'   pass \code{sig.level = NULL} explicitly to solve for the significance level.
#'   When computing power, the other arguments may be vectors and are recycled.
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Chapter 6.
#'
#' Fisher RA (1922). On the dominance ratio. \emph{Proceedings of the Royal Society
#'   of Edinburgh} 42, 321-341. \doi{10.1017/S0370164600023993} (arcsine transformation).
#' @examples
#' cppwr_2p_test(h = 0.3, n = 80)
#' cppwr_2p_test(h = "small", power = 0.8)
#' cppwr_2p_test(h = c(0.2, 0.3, 0.4), n = 80)$power
#' @export
cppwr_2p_test <- function(h=NULL,n=NULL,sig.level=0.05,power=NULL,alternative="two.sided"){
  alternative <- .match_alt(alternative)
  h <- .effect(h,"p",alternative)
  .check_min(n,1,"number of observations in each group")
  out <- .fill(list(h=h,n=n,sig.level=sig.level,power=power),
    function(a) grid_2p(a$h,a$n,a$sig.level,alternative),
    function(w,a) solve_2p(w,a$h,a$n,a$sig.level,a$power,alternative))
  .as_htest(c(out,alternative=alternative), .METHOD$p2, "same sample sizes")
}

#' Power for two proportions (unequal n)
#'
#' Equivalent to \code{pwr::pwr.2p2n.test}.
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @param n1,n2 Group sample sizes.
#' @inherit cppwr_2p_test references
#' @examples cppwr_2p2n_test(h = 0.3, n1 = 100, power = 0.8)
#' @export
cppwr_2p2n_test <- function(h=NULL,n1=NULL,n2=NULL,sig.level=0.05,power=NULL,alternative="two.sided"){
  alternative <- .match_alt(alternative)
  h <- .effect(h,"p",alternative)
  .check_min(n1,2,"number of observations in the first group")
  .check_min(n2,2,"number of observations in the second group")
  out <- .fill(list(h=h,n1=n1,n2=n2,sig.level=sig.level,power=power),
    function(a) grid_2p2n(a$h,a$n1,a$n2,a$sig.level,alternative),
    function(w,a) solve_2p2n(w,a$h,a$n1,a$n2,a$sig.level,a$power,alternative))
  .as_htest(c(out,alternative=alternative), .METHOD$p2n2, "different sample sizes")
}

#' Power for one proportion
#'
#' Equivalent to \code{pwr::pwr.p.test}.
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @param n Number of observations.
#' @inherit cppwr_2p_test references
#' @examples cppwr_p_test(h = 0.2, power = 0.95)
#' @export
cppwr_p_test <- function(h=NULL,n=NULL,sig.level=0.05,power=NULL,alternative="two.sided"){
  alternative <- .match_alt(alternative)
  h <- .effect(h,"p",alternative)
  .check_min(n,1,"number of observations")
  out <- .fill(list(h=h,n=n,sig.level=sig.level,power=power),
    function(a) grid_p(a$h,a$n,a$sig.level,alternative),
    function(w,a) solve_p(w,a$h,a$n,a$sig.level,a$power,alternative))
  .as_htest(c(out,alternative=alternative), .METHOD$p)
}

#' Power for a normal mean (known variance)
#'
#' Equivalent to \code{pwr::pwr.norm.test}.
#' @param d Effect size (mean difference / sd), or "small", "medium" or "large".
#' @param n Number of observations.
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @references
#' Neyman J, Pearson ES (1933). On the problem of the most efficient tests of
#'   statistical hypotheses. \emph{Philosophical Transactions of the Royal Society of
#'   London A} 231, 289-337. \doi{10.1098/rsta.1933.0009}
#' @examples cppwr_norm_test(d = 0.2, power = 0.8)
#' @export
cppwr_norm_test <- function(d=NULL,n=NULL,sig.level=0.05,power=NULL,alternative="two.sided"){
  alternative <- .match_alt(alternative)
  d <- .effect(d,"t",alternative)
  .check_min(n,1,"number of observations")
  out <- .fill(list(d=d,n=n,sig.level=sig.level,power=power),
    function(a) grid_norm(a$d,a$n,a$sig.level,alternative),
    function(w,a) solve_norm(w,a$d,a$n,a$sig.level,a$power,alternative))
  .as_htest(c(out,alternative=alternative), .METHOD$norm)
}

#' Power for a correlation
#'
#' Equivalent to \code{pwr::pwr.r.test}.
#' @param n Number of observations (pairs).
#' @param r Correlation, or "small", "medium" or "large".
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Chapter 3 and
#'   equation 12.3.3.
#'
#' Fisher RA (1915). Frequency distribution of the values of the correlation
#'   coefficient in samples from an indefinitely large population. \emph{Biometrika}
#'   10(4), 507-521. \doi{10.1093/biomet/10.4.507}
#'
#' Fisher RA (1921). On the "probable error" of a coefficient of correlation
#'   deduced from a small sample. \emph{Metron} 1, 3-32 (z transformation).
#'
#' Pearson ES, Hartley HO (1954). \emph{Biometrika Tables for Statisticians},
#'   volume I. Cambridge University Press (bias term, as cited by Cohen 1988, p. 546).
#' @examples cppwr_r_test(r = 0.3, power = 0.8)
#' @export
cppwr_r_test <- function(n=NULL,r=NULL,sig.level=0.05,power=NULL,alternative="two.sided"){
  alternative <- .match_alt(alternative)
  r <- .effect(r,"r",alternative)
  .check_min(n,4,"number of observations")
  if(!is.null(r) && any(abs(r) > 1, na.rm=TRUE)) stop("r must be in [-1, 1]", call.=FALSE)
  out <- .fill(list(n=n,r=r,sig.level=sig.level,power=power),
    function(a) grid_r(a$n,a$r,a$sig.level,alternative),
    function(w,a) solve_r(w,a$n,a$r,a$sig.level,a$power,alternative))
  .as_htest(c(out,alternative=alternative), .METHOD$r)
}

#' Power for balanced one-way ANOVA
#'
#' Equivalent to \code{pwr::pwr.anova.test}.
#' @param k Number of groups.
#' @param n Number of observations per group.
#' @param f Effect size, or "small", "medium" or "large".
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Chapter 8.
#'
#' Tang PC (1938). The power function of the analysis of variance tests with tables
#'   and illustrations of their use. \emph{Statistical Research Memoirs} 2, 126-149.
#'
#' Patnaik PB (1949). The non-central chi-squared and F-distributions and their
#'   applications. \emph{Biometrika} 36(1-2), 202-232. \doi{10.1093/biomet/36.1-2.202}
#' @examples cppwr_anova_test(k = 4, f = 0.28, power = 0.8)
#' @export
cppwr_anova_test <- function(k=NULL,n=NULL,f=NULL,sig.level=0.05,power=NULL){
  f <- .check_min(.effect(f,"anov"),0,"f")
  .check_min(k,2,"number of groups")
  .check_min(n,2,"number of observations in each group")
  out <- .fill(list(k=k,n=n,f=f,sig.level=sig.level,power=power),
    function(a) grid_anova(a$f,a$k,a$n,a$sig.level),
    function(w,a) solve_anova(w,a$f,a$k,a$n,a$sig.level,a$power))
  .as_htest(out, .METHOD$anova, "n is number in each group")
}

#' Power for chi-squared test
#'
#' Equivalent to \code{pwr::pwr.chisq.test}.
#' @param w Effect size, or "small", "medium" or "large".
#' @param N Total number of observations.
#' @param df Degrees of freedom. Always required; it cannot be solved for.
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Chapter 7.
#'
#' Pearson K (1900). On the criterion that a given system of deviations from the
#'   probable in the case of a correlated system of variables is such that it can be
#'   reasonably supposed to have arisen from random sampling. \emph{Philosophical
#'   Magazine} 50(302), 157-175. \doi{10.1080/14786440009463897}
#'
#' Patnaik PB (1949). The non-central chi-squared and F-distributions and their
#'   applications. \emph{Biometrika} 36(1-2), 202-232. \doi{10.1093/biomet/36.1-2.202}
#' @examples cppwr_chisq_test(w = 0.3, df = 3, power = 0.8)
#' @export
cppwr_chisq_test <- function(w=NULL,N=NULL,df=NULL,sig.level=0.05,power=NULL){
  if(is.null(df)) stop("df must be supplied", call.=FALSE)
  if(!is.numeric(df) || any(df <= 0, na.rm=TRUE)) stop("df must be positive", call.=FALSE)
  w <- .check_min(.effect(w,"chisq"),0,"w")
  .check_min(N,1,"number of observations")
  out <- .fill(list(w=w,N=N,sig.level=sig.level,power=power),
    function(a) grid_chisq(a$w,a$N,a$df,a$sig.level),
    function(which,a) solve_chisq(which,a$w,a$N,a$df,a$sig.level,a$power),
    fixed=list(df=df))
  .as_htest(list(w=out$w,N=out$N,df=df,sig.level=out$sig.level,power=out$power),
            .METHOD$chisq, "N is the number of observations")
}

#' Power for the general linear model (Cohen's f2)
#'
#' Equivalent to \code{pwr::pwr.f2.test}.
#' @param u,v Numerator and denominator degrees of freedom.
#' @param f2 Effect size, or "small", "medium" or "large".
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Chapter 9.
#'
#' Patnaik PB (1949). The non-central chi-squared and F-distributions and their
#'   applications. \emph{Biometrika} 36(1-2), 202-232. \doi{10.1093/biomet/36.1-2.202}
#' @examples cppwr_f2_test(u = 5, f2 = 0.1, power = 0.8)
#' @export
cppwr_f2_test <- function(u=NULL,v=NULL,f2=NULL,sig.level=0.05,power=NULL){
  f2 <- .check_min(.effect(f2,"f2"),0,"f2")
  .check_min(u,1,"degrees of freedom u")
  .check_min(v,1,"degrees of freedom v")
  out <- .fill(list(u=u,v=v,f2=f2,sig.level=sig.level,power=power),
    function(a) grid_f2(a$u,a$v,a$f2,a$sig.level),
    function(w,a) solve_f2(w,a$u,a$v,a$f2,a$sig.level,a$power))
  .as_htest(out, .METHOD$f2)
}

#' Power for a t-test (one-sample, two-sample, or paired)
#'
#' Equivalent to \code{pwr::pwr.t.test}.
#' @param n Number of observations (per group for two-sample, pairs for paired).
#' @param d Effect size (Cohen's d), or "small", "medium" or "large".
#' @param type "two.sample", "one.sample", or "paired".
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Chapter 2.
#'
#' Student (1908). The probable error of a mean. \emph{Biometrika} 6(1), 1-25.
#'   \doi{10.2307/2331554}
#'
#' Johnson NL, Welch BL (1940). Applications of the non-central t-distribution.
#'   \emph{Biometrika} 31(3-4), 362-389. \doi{10.1093/biomet/31.3-4.362}
#'
#' Owen DB (1965). The power of Student's t-test. \emph{Journal of the American
#'   Statistical Association} 60(309), 320-333. \doi{10.1080/01621459.1965.10480794}
#' @examples
#' cppwr_t_test(d = 0.5, power = 0.8)
#' cppwr_t_test(d = "medium", n = c(20, 40, 60), type = "paired")$power
#' @export
cppwr_t_test <- function(n=NULL,d=NULL,sig.level=0.05,power=NULL,
                          type=c("two.sample","one.sample","paired"),
                          alternative="two.sided"){
  type <- match.arg(type)
  alternative <- .match_alt(alternative)
  d <- .effect(d,"t",alternative)
  if(!is.null(n) && (!is.numeric(n) || any(n <= 1, na.rm=TRUE)))
    stop("number of observations must be greater than 1", call.=FALSE)
  out <- .fill(list(n=n,d=d,sig.level=sig.level,power=power),
    function(a) grid_t(a$d,a$n,a$sig.level,type,alternative),
    function(w,a) solve_t(w,a$d,a$n,a$sig.level,a$power,type,alternative))
  note <- switch(type, two.sample="n is number in *each* group",
                 paired="n is number of *pairs*", NULL)
  .as_htest(c(out,alternative=alternative), .METHOD[[type]], note)
}

#' Power for a two-sample t-test with unequal n
#'
#' Equivalent to \code{pwr::pwr.t2n.test}.
#' @param n1,n2 Group sample sizes.
#' @param d Effect size (Cohen's d), or "small", "medium" or "large".
#' @inheritParams cppwr_2p_test
#' @inherit cppwr_2p_test return details
#' @inherit cppwr_t_test references
#' @examples cppwr_t2n_test(n1 = 30, d = 0.6, power = 0.8)
#' @export
cppwr_t2n_test <- function(n1=NULL,n2=NULL,d=NULL,sig.level=0.05,power=NULL,alternative="two.sided"){
  alternative <- .match_alt(alternative)
  d <- .effect(d,"t",alternative)
  .check_min(n1,2,"number of observations in the first group")
  .check_min(n2,2,"number of observations in the second group")
  out <- .fill(list(n1=n1,n2=n2,d=d,sig.level=sig.level,power=power),
    function(a) grid_t2n(a$d,a$n1,a$n2,a$sig.level,alternative),
    function(w,a) solve_t2n(w,a$d,a$n1,a$n2,a$sig.level,a$power,alternative))
  .as_htest(c(out,alternative=alternative), .METHOD$t2n)
}
