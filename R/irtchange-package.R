#' irtchange: Hypothesis Tests of Individual Change Under Item Response Theory
#'
#' Tests whether a person's latent trait changed between occasions, given
#' calibrated item parameters. Start with \code{\link{ic_items}} to describe
#' the items, then \code{\link{ic_change}} to run the Wald, likelihood ratio
#' and score tests. \code{\link{ic_power}} estimates Type I error and power
#' for a planned design, and \code{\link{ic_references}} lists the sources.
#'
#' @keywords internal
#' @importFrom stats plogis pchisq pnorm p.adjust rnorm runif setNames
#' @importFrom utils combn
"_PACKAGE"
