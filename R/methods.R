#' @export
print.ic_change <- function(x, ...) {
  s <- x$settings
  r <- x$results
  cat("Individual change tests (irtchange)\n")
  cat(sprintf("  Persons: %d | occasions: %d | dimensions: %d\n",
              nrow(r), s$n_occasions, s$n_dims))
  cat(sprintf("  Estimator: %s | p-values: %s%s | alpha = %.3g%s\n",
              s$estimator, s$p_method,
              if (s$p_method == "bootstrap") sprintf(" (%d replicates)", s$n_boot) else "",
              s$alpha, if (s$p_adjust != "none") sprintf(" | adjusted across persons: %s", s$p_adjust) else ""))
  if (any(r$extreme))
    cat(sprintf("  Extreme response patterns (estimate at boundary or MAP): %d persons\n", sum(r$extreme)))
  cat("\nPersons flagged as changed:\n")
  for (tt in s$tests) {
    dec <- r[[paste0("decision_", tt)]]
    k <- sum(dec != "no change", na.rm = TRUE)
    extra <- if (s$n_dims == 1 && s$n_occasions == 2)
      sprintf(" (%d increase, %d decrease)", sum(dec == "increase", na.rm = TRUE),
              sum(dec == "decrease", na.rm = TRUE)) else ""
    cat(sprintf("  %-6s %d of %d (%.1f%%)%s\n", .test_label(tt), k, nrow(r),
                100 * k / nrow(r), extra))
  }
  invisible(x)
}

.test_label <- function(tt) c(wald = "Wald", lr = "LR", score = "Score")[[tt]]

#' Summarize individual change results
#'
#' @param object An \code{"ic_change"} object.
#' @param ... Not used.
#' @return A list with a table of flag counts per test and a cross-table of
#'   agreement between tests, printed as a short report.
#' @export
summary.ic_change <- function(object, ...) {
  r <- object$results
  s <- object$settings
  counts <- data.frame(
    test = vapply(s$tests, .test_label, character(1)),
    flagged = vapply(s$tests, function(tt) sum(r[[paste0("decision_", tt)]] != "no change", na.rm = TRUE), numeric(1)),
    rate = vapply(s$tests, function(tt) mean(r[[paste0("decision_", tt)]] != "no change", na.rm = TRUE), numeric(1)),
    row.names = NULL)
  flags <- sapply(s$tests, function(tt) r[[paste0("decision_", tt)]] != "no change")
  if (is.null(dim(flags))) flags <- matrix(flags, nrow = 1, dimnames = list(NULL, s$tests))
  agree <- table(pattern = apply(flags, 1, function(v)
    paste(ifelse(v, toupper(s$tests), "-"), collapse = " ")))
  out <- list(counts = counts, agreement = agree, n = nrow(r),
              extreme = sum(r$extreme), settings = s)
  class(out) <- "summary.ic_change"
  out
}

#' @export
print.summary.ic_change <- function(x, ...) {
  cat(sprintf("Individual change tests: %d persons, %d occasions, %d dimension(s)\n\n",
              x$n, x$settings$n_occasions, x$settings$n_dims))
  cc <- x$counts
  cc$rate <- sprintf("%.1f%%", 100 * cc$rate)
  print(cc, row.names = FALSE)
  cat("\nAgreement between tests (flag patterns):\n")
  print(x$agreement)
  if (x$extreme > 0)
    cat(sprintf("\n%d person(s) had an extreme pattern on at least one occasion; read their results with care.\n", x$extreme))
  invisible(x)
}

#' Plot individual change results
#'
#' For one dimension and two occasions, plots the occasion-2 estimate
#' against the occasion-1 estimate, marking persons flagged by the chosen
#' test. Otherwise plots the omnibus p-values of the chosen test.
#'
#' @param x An \code{"ic_change"} object.
#' @param test Which test to display (default the first one computed).
#' @param ... Passed to \code{\link[graphics]{plot}}.
#' @return \code{x}, invisibly.
#' @export
plot.ic_change <- function(x, test = x$settings$tests[1], ...) {
  r <- x$results
  dec <- r[[paste0("decision_", test)]]
  if (x$settings$n_dims == 1 && x$settings$n_occasions == 2) {
    col <- ifelse(dec == "increase", "#1b7837", ifelse(dec == "decrease", "#b2182b", "grey55"))
    rng <- range(c(r$theta_t1, r$theta_t2), na.rm = TRUE)
    graphics::plot(r$theta_t1, r$theta_t2, col = col, pch = 19, xlim = rng, ylim = rng,
                   xlab = "Estimate, occasion 1", ylab = "Estimate, occasion 2",
                   main = sprintf("Individual change (%s test)", .test_label(test)), ...)
    graphics::abline(0, 1, lty = 2)
    graphics::legend("topleft", c("increase", "decrease", "no change"),
                     col = c("#1b7837", "#b2182b", "grey55"), pch = 19, bty = "n")
  } else {
    p <- r[[paste0("p_", test)]]
    graphics::plot(seq_along(p), p, pch = 19,
                   col = ifelse(dec != "no change", "#b2182b", "grey55"),
                   xlab = "Person", ylab = "p-value",
                   main = sprintf("Omnibus change test (%s)", .test_label(test)), ...)
    graphics::abline(h = x$settings$alpha, lty = 2)
  }
  invisible(x)
}
