#' Simulate item responses
#'
#' Draws responses to a calibrated item set for given trait values.
#'
#' @param items An item set (\code{\link{ic_items}} or a data frame of item
#'   parameters).
#' @param theta A numeric vector of trait values (unidimensional) or a matrix
#'   with one row per person and one column per dimension.
#' @param seed Optional random seed.
#' @return A numeric matrix of responses, persons in rows, items in columns.
#' @examples
#' it <- ic_items(data.frame(a = c(1, 1.5, 0.8), b = c(-1, 0, 1)))
#' ic_simulate(it, theta = rnorm(5), seed = 1)
#' @export
ic_simulate <- function(items, theta, seed = NULL) {
  items <- ic_items(items)
  if (!is.null(seed)) set.seed(seed)
  theta <- matrix(theta, ncol = items$D)
  out <- t(vapply(seq_len(nrow(theta)), function(i) .draw(items, theta[i, ]),
                  numeric(length(items$type))))
  if (length(items$type) == 1) out <- matrix(out, ncol = 1)
  colnames(out) <- items$names
  out
}

#' Generate a generic item set for planning and examples
#'
#' Draws item parameters for a test of a given length, for simulation
#' studies. Slopes are log-normal (median 1.2), locations standard normal.
#'
#' @param n_items Number of items.
#' @param model \code{"2PL"}, \code{"3PL"}, \code{"GRM"} or \code{"GPCM"}.
#' @param n_cat Number of response categories for polytomous items.
#' @param n_dims Number of dimensions. With more than one, items load on one
#'   dimension each (simple structure), assigned in turn.
#' @param seed Optional random seed.
#' @return An item set of class \code{"ic_items"}.
#' @examples
#' ic_generate_items(10, "GRM", n_cat = 4, seed = 1)
#' @export
ic_generate_items <- function(n_items, model = c("2PL", "3PL", "GRM", "GPCM"),
                              n_cat = 4, n_dims = 1, seed = NULL) {
  model <- match.arg(model)
  if (!is.null(seed)) set.seed(seed)
  a <- exp(stats::rnorm(n_items, log(1.2), 0.25))
  A <- matrix(0, n_items, n_dims)
  A[cbind(seq_len(n_items), (seq_len(n_items) - 1) %% n_dims + 1)] <- a
  colnames(A) <- paste0("a", seq_len(n_dims))
  pars <- as.data.frame(A)
  if (model %in% c("2PL", "3PL")) {
    pars$d <- -a * stats::rnorm(n_items)
    if (model == "3PL") pars$g <- stats::runif(n_items, 0.1, 0.25)
  } else {
    K <- n_cat - 1
    for (j in seq_len(n_items)) {
      b <- sort(stats::rnorm(K, 0, 1)) + stats::rnorm(1, 0, 0.5)
      if (K > 1) b <- b + cumsum(c(0, rep(0.2, K - 1)))
      for (k in seq_len(K)) pars[j, paste0("d", k)] <- -a[j] * b[k]
    }
  }
  pars$model <- model
  ic_items(pars)
}

#' Type I error and power of individual change tests for a planned design
#'
#' Simulates many persons with a given trait value at the first occasion and
#' a given change at the second, applies \code{\link{ic_change}} and returns
#' the rejection rate of each test. With \code{change = 0} the rates
#' estimate the Type I error; otherwise they estimate power. Use it to judge
#' whether a planned test form is long enough to detect the change that
#' matters in a given setting, without relying on published rules of thumb.
#'
#' @param items Item set for both occasions, or a list of two item sets.
#' @param theta1 Trait value(s) at occasion 1: a vector of values to
#'   evaluate (unidimensional), or a matrix with one row per value
#'   (multidimensional).
#' @param change Change in the trait between occasions: a number (or a
#'   vector of length \code{n_dims}), applied to every \code{theta1}.
#' @param n_rep Simulated persons per \code{theta1} value (default 500).
#' @param tests,estimator,extreme,info_at,alpha Passed to
#'   \code{\link{ic_change}}. Bootstrap p-values are not used here.
#' @param seed Optional random seed.
#' @return A data frame with one row per \code{theta1} value and the
#'   rejection rate of each test, with a Monte Carlo standard error.
#' @examples
#' it <- ic_generate_items(20, "2PL", seed = 1)
#' ic_power(it, theta1 = c(-1, 0, 1), change = 0, n_rep = 100, seed = 2)
#' @export
ic_power <- function(items, theta1 = 0, change = 0, n_rep = 500,
                     tests = c("wald", "lr", "score"), estimator = "ML",
                     extreme = "MAP", info_at = "pooled", alpha = 0.05,
                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  it_list <- if (inherits(items, "ic_items") || is.data.frame(items)) {
    rep(list(ic_items(items)), 2)
  } else lapply(items, ic_items)
  D <- it_list[[1]]$D
  th1 <- matrix(theta1, ncol = D)
  change <- rep_len(change, D)
  out <- lapply(seq_len(nrow(th1)), function(r) {
    t1 <- matrix(th1[r, ], n_rep, D, byrow = TRUE)
    t2 <- sweep(t1, 2, change, "+")
    pre <- ic_simulate(it_list[[1]], t1)
    post <- ic_simulate(it_list[[2]], t2)
    fit <- ic_change(it_list, list(pre, post), tests = tests,
                     estimator = estimator, extreme = extreme,
                     info_at = info_at, alpha = alpha)
    res <- data.frame(t(th1[r, ]))
    names(res) <- if (D == 1) "theta1" else paste0("theta1_d", seq_len(D))
    res$change <- paste(change, collapse = ",")
    for (tt in tests) {
      rate <- mean(fit$results[[paste0("p_", tt)]] <= alpha, na.rm = TRUE)
      res[[paste0("reject_", tt)]] <- rate
      res[[paste0("mcse_", tt)]] <- sqrt(rate * (1 - rate) / n_rep)
    }
    res$extreme_rate <- mean(fit$results$extreme)
    res
  })
  do.call(rbind, out)
}
