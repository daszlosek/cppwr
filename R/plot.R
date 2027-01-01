# Power at 21 sample sizes around the one in `x`, from a single C++ grid call.
.power_curve <- function(x) {
  key <- names(.METHOD)[match(x$method, unlist(.METHOD))]
  if (is.na(key) || key == "f2")
    stop("plotting is not supported for: ", x$method, call. = FALSE)
  if (length(x$power) != 1L)
    stop("can only plot a single power calculation", call. = FALSE)
  unequal <- key %in% c("p2n2", "t2n")
  n <- if (unequal) x$n1 + x$n2 else if (key == "chisq") x$N else x$n
  size <- seq(10, max(n * 1.5, n + 30), length.out = 21)
  if (unequal) {                       # keep the n1:n2 ratio
    n1 <- ceiling(size * x$n1 / n)
    n2 <- size - n1
    n1[n1 < 2 | n2 < 2] <- NA          # C++ returns NA for these rows
  }
  v <- function(value) rep(value, length(size))
  s <- x$sig.level
  a <- x$alternative
  power <- switch(key,
    p2    = grid_2p(v(x$h), size, s, a),
    p2n2  = grid_2p2n(v(x$h), n1, n2, s, a),
    p     = grid_p(v(x$h), size, s, a),
    norm  = grid_norm(v(x$d), size, s, a),
    r     = grid_r(size, v(x$r), s, a),
    anova = grid_anova(v(x$f), v(x$k), size, s),
    chisq = grid_chisq(v(x$w), size, v(x$df), s),
    mcnemar = grid_mcnemar(v(x$p10), v(x$p01), size, s, a),
    t2n   = grid_t2n(v(x$d), n1, n2, s, a),
    grid_t(v(x$d), size, s, key, a))
  list(n = n, data = data.frame(sample_size = size, power = power))
}

#' Plot power against sample size
#'
#' Equivalent to \code{pwr}'s plot method: the power curve around the sample size
#' in \code{x}, which is marked with a dotted line. The curve is computed in C++.
#' Uses \pkg{ggplot2} if installed, otherwise base graphics. As in \pkg{pwr},
#' \code{cppwr_f2_test} results cannot be plotted.
#' @param x A result from one of the \code{cppwr_*_test} functions.
#' @param xlab,ylab,main Axis labels and title.
#' @param ... Ignored.
#' @return A ggplot object, or \code{NULL} invisibly with base graphics.
#' @examples plot(cppwr_t_test(d = 0.5, power = 0.8))
#' @export
plot.cppwr_htest <- function(x, xlab = "sample size", ylab = "power", main = NULL, ...) {
  curve <- .power_curve(x)
  n <- ceiling(curve$n)
  if (is.null(main)) main <- paste(strwrap(x$method, 60), collapse = "\n")
  info <- x[intersect(c("h", "d", "r", "f", "w", "k", "df", "n1", "n2", "p10", "p01", "sig.level", "alternative"), names(x))]
  info <- lapply(info, function(v) if (is.numeric(v)) signif(v, 4) else v)
  sub <- paste(c(paste(names(info), info, sep = " = "),
                 paste("sample size =", n)), collapse = ", ")
  pct <- function(p) paste0(100 * p, "%")
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    sample_size <- power <- NULL       # column names, for R CMD check
    return(
      ggplot2::ggplot(curve$data, ggplot2::aes(x = sample_size, y = power)) +
        ggplot2::geom_line(colour = "red", na.rm = TRUE) +
        ggplot2::geom_point(na.rm = TRUE) +
        ggplot2::geom_vline(xintercept = n, linetype = 3, colour = "darkblue") +
        ggplot2::scale_y_continuous(labels = pct, limits = c(0, 1)) +
        ggplot2::labs(x = xlab, y = ylab, title = main, subtitle = sub)
    )
  }
  plot(curve$data$sample_size, curve$data$power, type = "o", pch = 16, col = "red",
       ylim = c(0, 1), yaxt = "n", xlab = xlab, ylab = ylab, main = main)
  ticks <- seq(0, 1, 0.25)
  graphics::axis(2, at = ticks, labels = pct(ticks), las = 1)
  graphics::abline(v = n, lty = 3, col = "darkblue")
  graphics::mtext(sub, cex = 0.8)
  invisible(NULL)
}
