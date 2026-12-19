#' Key references behind the tests
#'
#' Returns the sources that define or evaluate the tests in this package,
#' with the place in each source and a short statement from it, so users can
#' check them.
#'
#' @return A data frame with columns \code{reference}, \code{location} and
#'   \code{statement}.
#' @examples
#' ic_references()[, c("reference", "location")]
#' @export
ic_references <- function() {
  data.frame(
    reference = c(
      "Finkelman, M. D., Weiss, D. J., & Kim-Kang, G. (2010). Item selection and hypothesis testing for the adaptive measurement of change. Applied Psychological Measurement, 34(4), 238-254. https://doi.org/10.1177/0146621609344844",
      "Wang, C., & Weiss, D. J. (2018). Multivariate hypothesis testing methods for evaluating significant individual change. Applied Psychological Measurement, 42(3), 221-239. https://doi.org/10.1177/0146621617726787",
      "Wang, C., & Weiss, D. J. (2018). (as above)",
      "Jabrayilov, R., Emons, W. H. M., & Sijtsma, K. (2016). Comparison of classical test theory and item response theory in individual change assessment. Applied Psychological Measurement, 40(8), 559-572.",
      "Cooperman, A. W., Weiss, D. J., & Wang, C. (2022). Robustness of adaptive measurement of change to item parameter estimation error. Educational and Psychological Measurement, 82(4), 643-677. https://doi.org/10.1177/00131644211033902",
      "Cooperman, A. W., Weiss, D. J., & Wang, C. (2022). (as above)",
      "Jacobson, N. S., & Truax, P. (1991). Clinical significance: A statistical approach to defining meaningful change in psychotherapy research. Journal of Consulting and Clinical Psychology, 59(1), 12-19. https://doi.org/10.1037/0022-006X.59.1.12"
    ),
    location = c(
      "Abstract, p. 238",
      "Discussion and Conclusion (PMC author manuscript PMC5985704)",
      "Introduction (PMC5985704)",
      "Abstract, p. 559 (PMC5978722)",
      "Software section (PMC9228691)",
      "Method, trait estimation (PMC9228691)",
      "Source of the classical reliable change index"
    ),
    statement = c(
      "Introduces two new test statistics for detecting change with adaptive measurement of change (summary of the abstract; the abstract reports Type I error closer to nominal and higher power for small changes).",
      "\"both the ST and LR test provided good balance between high power and low Type I error rate.\"",
      "\"This and similar applications call for methods for reliably evaluating the significance of individual change.\"",
      "\"IRT is indeed superior to CTT in individual change detection, provided that the tests consist of at least 20 items.\"",
      "\"The code for these analyses is available on request.\"",
      "Persons without a mixed response vector were scored by maximum a posteriori estimation with a standard normal prior (paraphrase).",
      "Defines the reliable change index that the IRT Wald (Z) test generalizes (cited for background; not quoted)."
    ),
    stringsAsFactors = FALSE)
}
