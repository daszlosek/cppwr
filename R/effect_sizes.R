#' Effect size h for two proportions (arcsine transform)
#'
#' Equivalent to \code{pwr::ES.h}.
#' @param p1,p2 Proportions. Vectors are allowed and are recycled.
#' @return The effect size h.
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Equation 6.2.2, p. 181.
#'
#' Fisher RA (1922). On the dominance ratio. \emph{Proceedings of the Royal Society
#'   of Edinburgh} 42, 321-341. \doi{10.1017/S0370164600023993} (arcsine transformation).
#' @examples cppwr_es_h(0.5, 0.3)
#' @export
cppwr_es_h <- function(p1, p2) es_h_cpp(as.numeric(p1), as.numeric(p2))

#' Effect size w1 for goodness-of-fit chi-squared tests
#'
#' Equivalent to \code{pwr::ES.w1}.
#' @param P0,P1 Numeric vectors of null and alternative probabilities.
#' @return The effect size w1.
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Equation 7.2.1, p. 216.
#' @examples cppwr_es_w1(rep(0.25, 4), c(0.375, rep(0.625 / 3, 3)))
#' @export
cppwr_es_w1 <- function(P0, P1) es_w1_cpp(as.numeric(P0), as.numeric(P1))

#' Effect size w2 for association chi-squared tests
#'
#' Equivalent to \code{pwr::ES.w2}.
#' @param P A probability table (matrix summing to 1).
#' @return The effect size w2.
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Equation 7.2.1, p. 216.
#' @examples cppwr_es_w2(rbind(c(0.22, 0.35, 0.03), c(0.23, 0.10, 0.07))) # Cohen, Table 7.2.1
#' @export
cppwr_es_w2 <- function(P) es_w2_cpp(as.matrix(P))

#' Conventional effect sizes (Cohen)
#'
#' Equivalent to \code{pwr::cohen.ES}. Returns the conventional small/medium/
#' large effect size for a given test.
#' @param test One of "p","t","r","anov","chisq","f2".
#' @param size One of "small","medium","large".
#' @return A list of class \code{power.htest} with element \code{effect.size}.
#' @references
#' Cohen J (1988). \emph{Statistical Power Analysis for the Behavioral Sciences}, 2nd
#'   edition. Lawrence Erlbaum Associates, Hillsdale, NJ. Conventions: d, pp. 25-26; r,
#'   pp. 79-80; h, pp. 184-185; w, pp. 224-225; f, pp. 285-287; f2, pp. 413-414.
#' @examples cppwr_cohen_es("anov", "medium")
#' @export
cppwr_cohen_es <- function(test = c("p","t","r","anov","chisq","f2"),
                            size = c("small","medium","large")) {
  test <- match.arg(test); size <- match.arg(size)
  .as_htest(list(test = test, size = size, effect.size = cohen_es_cpp(test, size)),
            "Conventional effect size from Cohen (1988)")
}
