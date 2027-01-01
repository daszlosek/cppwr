# Internal helpers (not exported). R only validates, dispatches and builds the
# result object; every distribution, quantile and root is computed in C++.

# Identify which of the named arguments is NULL; exactly one must be.
.which_null <- function(lst) {
  nulls <- names(lst)[vapply(lst, is.null, logical(1))]
  if (length(nulls) != 1L)
    stop("exactly one of ", paste(names(lst), collapse = ", "),
         " must be NULL", call. = FALSE)
  nulls
}

# Same matching rules as pwr: partial matches allowed, anything else is an error.
.match_alt <- function(alternative)
  match.arg(alternative, c("two.sided", "less", "greater"))

.match_type <- function(type)
  match.arg(type, c("two.sample", "one.sample", "paired"))

# Probabilities (sig.level, power) must be numeric in [0, 1].
.check_prob <- function(x, name) {
  if (!is.null(x) && (!is.numeric(x) || any(x < 0 | x > 1, na.rm = TRUE)))
    stop(name, " must be numeric in [0, 1]", call. = FALSE)
  x
}

# Lower limits on sample sizes, degrees of freedom and one-signed effect sizes.
.check_min <- function(x, min, what) {
  if (!is.null(x) && (!is.numeric(x) || any(x < min, na.rm = TRUE)))
    stop(what, " must be at least ", min, call. = FALSE)
  x
}

# Accept "small"/"medium"/"large" as an effect size. Two-sided tests depend only
# on the magnitude, so report that, as pwr does.
.effect <- function(x, test, alternative = "none") {
  if (is.character(x))
    x <- cohen_es_cpp(test, match.arg(x, c("small", "medium", "large")))
  if (!is.null(x) && !is.numeric(x))
    stop("effect size must be numeric, or \"small\", \"medium\" or \"large\"", call. = FALSE)
  if (alternative == "two.sided" && !is.null(x)) abs(x) else x
}

.recycle <- function(lst) {
  len <- lengths(lst)
  N <- if (any(len == 0L)) 0L else max(len)
  if (N > 0L && any(N %% len != 0L))
    stop("arguments have incompatible lengths: ",
         paste0(names(lst), " (", len, ")", collapse = ", "), call. = FALSE)
  lapply(lst, function(x) rep_len(as.numeric(x), N))
}

# Fill in the one NULL element of `args`. Forward power is vectorized; solving
# for anything else takes single values. `fixed` holds inputs never solved for.
.fill <- function(args, forward, solve, fixed = list()) {
  which <- .which_null(args)
  .check_prob(args$sig.level, "sig.level")
  .check_prob(args$power, "power")
  if (which == "power") {
    known <- args[names(args) != "power"]
    args$power <- forward(.recycle(c(known, fixed)))
    return(args)
  }
  known <- c(args[names(args) != which], fixed)
  if (any(lengths(known) != 1L) || anyNA(unlist(known)))
    stop("solving for ", which, " needs a single, non-missing value for ",
         paste(names(known), collapse = ", "), call. = FALSE)
  known[[which]] <- NA_real_   # placeholder; C++ ignores it
  args[[which]] <- solve(which, known)
  args
}

# Discordant-pair probabilities: each in [0, 1], and not both zero or above 1 in
# total. Recycling follows R; .recycle() rejects incompatible lengths later.
.check_discordant <- function(p10, p01) {
  if (is.null(p10) || is.null(p01))
    stop("p10 and p01 must both be supplied", call. = FALSE)
  .check_prob(p10, "p10")
  .check_prob(p01, "p01")
  total <- suppressWarnings(p10 + p01)
  if (any(total <= 0 | total > 1 + 1e-12, na.rm = TRUE))
    stop("p10 + p01 must be greater than 0 and at most 1", call. = FALSE)
}

# Build the result. The extra class gives these objects their own plot method
# without replacing pwr's; printing is inherited from stats.
.as_htest <- function(lst, method, note = NULL) {
  lst$method <- method
  lst$note <- note
  structure(lst, class = c("cppwr_htest", "power.htest"))
}

# Method labels, shared with plot.cppwr_htest. Same text as pwr.
.METHOD <- list(
  p2   = "Difference of proportion power calculation for binomial distribution (arcsine transformation)",
  p2n2 = "difference of proportion power calculation for binomial distribution (arcsine transformation)",
  p    = "proportion power calculation for binomial distribution (arcsine transformation)",
  norm = "Mean power calculation for normal distribution with known variance",
  r    = "approximate correlation power calculation (arctangh transformation)",
  anova = "Balanced one-way analysis of variance power calculation",
  chisq = "Chi squared power calculation",
  f2   = "Multiple regression power calculation",
  two.sample = "Two-sample t test power calculation",
  one.sample = "One-sample t test power calculation",
  paired     = "Paired t test power calculation",
  t2n  = "t test power calculation",
  mcnemar = "McNemar test power calculation (paired proportions, normal approximation)"
)
