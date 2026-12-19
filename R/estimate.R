# Fisher scoring for the trait of one response vector.
# method: "ML" or "MAP" (multivariate normal prior with mean 0, covariance S).
# Returns theta, loglik (likelihood only), info at theta (likelihood only),
# converged flag and `extreme` flag (ML estimate ran past the bound).
.estimate_theta <- function(items, x, method = "ML", prior_cov = NULL,
                            bound = 6, start = NULL, maxit = 100, tol = 1e-6) {
  D <- items$D
  theta <- if (is.null(start)) numeric(D) else start
  Sinv <- if (method == "MAP") solve(prior_cov) else matrix(0, D, D)
  obj <- function(th, parts) parts$ll - 0.5 * as.numeric(t(th) %*% Sinv %*% th)
  parts <- .ll_parts(items, x, theta)
  cur <- obj(theta, parts)
  converged <- FALSE
  extreme <- FALSE
  for (it in seq_len(maxit)) {
    g <- parts$grad - as.numeric(Sinv %*% theta)
    H <- parts$info + Sinv
    step <- tryCatch(solve(H, g), error = function(e) {
      as.numeric(MASS_ginv(H) %*% g)
    })
    accepted <- FALSE
    for (h in 0:20) {
      cand <- theta + step / 2^h
      if (any(abs(cand) > bound)) {
        if (method == "ML") cand <- pmax(pmin(cand, bound), -bound) else next
      }
      p2 <- .ll_parts(items, x, cand)
      new <- obj(cand, p2)
      if (is.finite(new) && new >= cur - 1e-10) { accepted <- TRUE; break }
    }
    if (!accepted) break
    delta <- max(abs(cand - theta))
    theta <- cand; parts <- p2; cur <- new
    if (method == "ML" && any(abs(theta) >= bound - 1e-8)) { extreme <- TRUE; break }
    if (delta < tol) { converged <- TRUE; break }
  }
  info_lik <- .test_info(items, theta)
  list(theta = theta, ll = parts$ll, grad = parts$grad, info = info_lik,
       converged = converged, extreme = extreme)
}

# Moore-Penrose inverse without extra dependencies
MASS_ginv <- function(X, tol = sqrt(.Machine$double.eps)) {
  s <- svd(X)
  pos <- s$d > max(tol * s$d[1L], 0)
  if (!any(pos)) return(array(0, dim(X)[2L:1L]))
  s$v[, pos, drop = FALSE] %*% ((1 / s$d[pos]) * t(s$u[, pos, drop = FALSE]))
}

# A response pattern for which the ML estimate is infinite in a
# unidimensional model: all answers at the lowest or highest category.
.is_extreme_pattern <- function(items, x) {
  all(x == 0) || all(x == items$ncat - 1L)
}

# Estimate with the chosen strategy for extreme patterns.
.estimate_with_rule <- function(items, x, estimator, extreme_rule, prior_cov, bound) {
  if (estimator == "MAP") {
    est <- .estimate_theta(items, x, "MAP", prior_cov, bound)
    est$used <- "MAP"
    return(est)
  }
  if (.is_extreme_pattern(items, x)) {
    if (extreme_rule == "MAP") {
      est <- .estimate_theta(items, x, "MAP", prior_cov, bound)
      est$used <- "MAP"; est$extreme <- TRUE
      return(est)
    }
    est <- .estimate_theta(items, x, "ML", prior_cov, bound)
    est$used <- "bound"; est$extreme <- TRUE
    return(est)
  }
  est <- .estimate_theta(items, x, "ML", prior_cov, bound)
  if (est$extreme) {
    if (extreme_rule == "MAP") {
      est <- .estimate_theta(items, x, "MAP", prior_cov, bound)
      est$extreme <- TRUE
      est$used <- "MAP"
    } else est$used <- "bound"
  } else est$used <- "ML"
  est
}

#' Estimate latent traits from responses
#'
#' Maximum likelihood (ML) or maximum a posteriori (MAP) trait estimates with
#' standard errors from the expected test information, for persons answering
#' a calibrated item set. Missing responses (\code{NA}) are skipped.
#'
#' @param items An item set from \code{\link{ic_items}} or a data frame of
#'   item parameters.
#' @param resp A matrix or data frame of responses, persons in rows and items
#'   in columns (same order as \code{items}). Dichotomous items are scored
#'   0/1 and polytomous items 0, 1, ..., K.
#' @param estimator \code{"ML"} (default) or \code{"MAP"}.
#' @param extreme How to handle response patterns whose ML estimate is
#'   infinite (all lowest or all highest categories): \code{"MAP"} (default)
#'   switches to a MAP estimate for that pattern, \code{"bound"} keeps the ML
#'   estimate at the boundary given by \code{bound}.
#' @param prior_cov Prior covariance matrix for MAP estimation (default the
#'   identity matrix, i.e. independent standard normal priors).
#' @param bound Largest absolute trait value allowed (default 6).
#' @return A data frame with one row per person: trait estimates
#'   (\code{theta1}, ...), standard errors (\code{se1}, ...), the number of
#'   answered items and the estimation method used.
#' @examples
#' it <- ic_items(data.frame(a = rep(1.2, 15), b = seq(-2, 2, length.out = 15)))
#' resp <- ic_simulate(it, theta = c(-1, 0, 1), seed = 1)
#' ic_theta(it, resp)
#' @export
ic_theta <- function(items, resp, estimator = c("ML", "MAP"),
                     extreme = c("MAP", "bound"), prior_cov = NULL, bound = 6) {
  items <- ic_items(items)
  estimator <- match.arg(estimator)
  extreme <- match.arg(extreme)
  resp <- .check_resp(items, resp)
  D <- items$D
  if (is.null(prior_cov)) prior_cov <- diag(D)
  out <- t(vapply(seq_len(nrow(resp)), function(i) {
    ok <- !is.na(resp[i, ])
    if (!any(ok)) return(c(rep(NA_real_, 2 * D), 0, NA_real_))
    it <- .items_subset(items, which(ok))
    est <- .estimate_with_rule(it, resp[i, ok], estimator, extreme, prior_cov, bound)
    info <- .test_info(it, est$theta)
    if (est$used == "MAP") info <- info + solve(prior_cov)
    V <- tryCatch(solve(info), error = function(e) MASS_ginv(info))
    c(est$theta, sqrt(pmax(diag(V), 0)), sum(ok),
      match(est$used, c("ML", "MAP", "bound")))
  }, numeric(2 * D + 2)))
  if (nrow(resp) == 1) out <- matrix(out, nrow = 1)
  res <- data.frame(out[, seq_len(2 * D), drop = FALSE])
  names(res) <- c(paste0("theta", seq_len(D)), paste0("se", seq_len(D)))
  res$n_items <- as.integer(out[, 2 * D + 1])
  res$method <- c("ML", "MAP", "bound")[out[, 2 * D + 2]]
  rownames(res) <- rownames(resp)
  res
}

.check_resp <- function(items, resp) {
  resp <- as.matrix(resp)
  if (is.null(dim(resp))) resp <- matrix(resp, nrow = 1)
  if (ncol(resp) != length(items$type))
    stop(sprintf("Responses have %d columns but the item set has %d items.",
                 ncol(resp), length(items$type)))
  storage.mode(resp) <- "double"
  bad <- vapply(seq_len(ncol(resp)), function(j) {
    v <- resp[, j]; v <- v[!is.na(v)]
    any(v != round(v)) || any(v < 0) || any(v > items$ncat[j] - 1)
  }, logical(1))
  if (any(bad))
    stop("Responses out of range for item(s): ", paste(items$names[bad], collapse = ", "),
         ". Score dichotomous items 0/1 and polytomous items 0, 1, ..., K.")
  resp
}
