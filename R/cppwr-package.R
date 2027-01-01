#' cppwr: Fast power calculations via C++ / Boost.Math
#'
#' A reimplementation of the power-analysis functions in the \pkg{pwr} package
#' (Champely 2020), which follow Cohen (1988), plus power for McNemar's test. All
#' distributions, quantiles and roots are computed in C++ with Boost.Math. Missing
#' parameters are found with TOMS Algorithm 748 (Alefeld, Potra and Shi 1995), and
#' the \code{cppwr_grid_*} functions evaluate a whole parameter surface in a single
#' compiled loop.
#'
#' See \code{vignette("cppwr")} for an introduction. The sources for each method
#' are on the help page of its test function.
#'
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. 
#'
#' Champely S (2020). \emph{pwr: Basic Functions for Power Analysis}. R package
#'   version 1.3-0. \doi{10.32614/CRAN.package.pwr}
#'
#' Alefeld GE, Potra FA, Shi Y (1995). Algorithm 748: enclosing zeros of continuous
#'   functions. \emph{ACM Transactions on Mathematical Software} 21(3), 327-344.
#'   \doi{10.1145/210089.210111}
#'
#' Benton D, Krishnamoorthy K (2003). Computing discrete mixtures of continuous
#'   distributions: noncentral chisquare, noncentral t and the distribution of the
#'   square of the sample multiple correlation coefficient. \emph{Computational
#'   Statistics & Data Analysis} 43(2), 249-267. \doi{10.1016/S0167-9473(02)00283-9}
#' @keywords internal
#' @useDynLib cppwr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
