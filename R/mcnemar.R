#' Power for McNemar's test (two paired proportions)
#'
#' Normal-approximation power for comparing two proportions measured on the same
#' subjects, such as two diagnostic tests. Not part of \pkg{pwr}.
#' @param p10 Probability that a pair is positive on the first measurement only.
#' @param p01 Probability that a pair is positive on the second measurement only.
#' @param n Number of pairs.
#' @param sig.level Significance level.
#' @param power Power.
#' @param alternative "two.sided", "greater" (\code{p10 > p01}), or "less"
#'   (\code{p10 < p01}).
#' @return Object of class \code{power.htest}.
#' @details Leave exactly one of \code{n}, \code{sig.level} and \code{power}
#'   \code{NULL} to compute it. \code{p10} and \code{p01} are always required. When
#'   computing power, inputs may be vectors and are recycled.
#'
#'   Only discordant pairs carry information: \code{p10 - p01} is the difference
#'   between the two proportions. \code{n} counts all pairs, not just discordant
#'   ones. The approximation is for the test without continuity correction; the
#'   exact or corrected test has lower power in small samples.
#' @references
#' McNemar Q (1947). Note on the sampling error of the difference between
#'   correlated proportions or percentages. \emph{Psychometrika} 12(2), 153-157.
#'   \doi{10.1007/BF02295996}
#'
#' Connor RJ (1987). Sample size for testing differences in proportions for the
#'   paired-sample design. \emph{Biometrics} 43(1), 207-211. \doi{10.2307/2531961}
#' @examples
#' cppwr_mcnemar_test(p10 = 0.2, p01 = 0.3, power = 0.9)
#' cppwr_mcnemar_test(p10 = 0.2, p01 = 0.3, n = c(100, 200, 400))$power
#' @export
cppwr_mcnemar_test <- function(p10=NULL,p01=NULL,n=NULL,sig.level=0.05,power=NULL,alternative="two.sided"){
  alternative <- .match_alt(alternative)
  .check_discordant(p10,p01)
  .check_min(n,1,"number of pairs")
  if(is.null(n) && any(p10 == p01, na.rm=TRUE))
    stop("p10 and p01 must differ to solve for n", call.=FALSE)
  out <- .fill(list(n=n,sig.level=sig.level,power=power),
    function(a) grid_mcnemar(a$p10,a$p01,a$n,a$sig.level,alternative),
    function(w,a) solve_mcnemar(w,a$p10,a$p01,a$n,a$sig.level,a$power,alternative),
    fixed=list(p10=p10,p01=p01))
  .as_htest(c(list(p10=p10,p01=p01),out,alternative=alternative),
            .METHOD$mcnemar, "n is number of *pairs*")
}

#' Grid power for McNemar's test
#' @param p10,p01,n Equal-length numeric vectors; see \code{\link{cppwr_mcnemar_test}}.
#' @inheritParams cppwr_grid_2p
#' @return Numeric vector of power values.
#' @seealso \code{\link{cppwr_mcnemar_test}} for the method and references.
#' @export
cppwr_grid_mcnemar <- function(p10,p01,n,sig.level=0.05,alternative="two.sided"){
  .check_discordant(p10,p01)
  grid_mcnemar(as.numeric(p10),as.numeric(p01),as.numeric(n),.check_prob(sig.level,"sig.level"),.match_alt(alternative))
}
