# Log-likelihood, score (gradient) and expected (Fisher) information of one
# response vector at theta. `items` must already be restricted to the
# answered items; `x` is the matching response vector (no NA).
.ll_parts <- function(items, x, theta, need = c("ll", "grad", "info")) {
  D <- items$D
  z0 <- as.numeric(items$A %*% theta)
  ll <- 0
  grad <- numeric(D)
  info <- matrix(0, D, D)
  # per-item scalar contributions: dl/dz (score weight) and Fisher weight
  sw <- numeric(length(x))
  fw <- numeric(length(x))
  for (j in seq_along(x)) {
    tj <- items$type[j]
    dj <- items$d[[j]]
    xj <- x[j]
    if (tj == "dich") {
      s <- stats::plogis(z0[j] + dj)
      gj <- items$g[j]
      P <- gj + (1 - gj) * s
      P <- min(max(P, 1e-12), 1 - 1e-12)
      dP <- (1 - gj) * s * (1 - s)
      ll <- ll + if (xj == 1) log(P) else log(1 - P)
      sw[j] <- (xj - P) / (P * (1 - P)) * dP
      fw[j] <- dP^2 / (P * (1 - P))
    } else if (tj == "grm") {
      cs <- c(1, stats::plogis(z0[j] + dj), 0)      # P(X >= k), k = 0..K+1
      w <- cs * (1 - cs)                            # derivative weights
      P <- pmax(cs[-length(cs)] - cs[-1], 1e-12)    # category probabilities
      k <- xj + 1
      ll <- ll + log(P[k])
      sw[j] <- (w[k] - w[k + 1]) / P[k]
      fw[j] <- sum((w[-length(w)] - w[-1])^2 / P)
    } else {
      K <- length(dj)
      eta <- c(0, cumsum(z0[j] + dj))               # categories 0..K
      eta <- eta - max(eta)
      P <- exp(eta) / sum(exp(eta))
      P <- pmax(P, 1e-12)
      cats <- 0:K
      EX <- sum(cats * P)
      ll <- ll + log(P[xj + 1])
      sw[j] <- xj - EX
      fw[j] <- sum(cats^2 * P) - EX^2
    }
  }
  A <- items$A
  if ("grad" %in% need) grad <- as.numeric(crossprod(A, sw))
  if ("info" %in% need) info <- crossprod(A * fw, A)
  list(ll = ll, grad = grad, info = info)
}

# Expected test information at theta for an item set (all items)
.test_info <- function(items, theta) {
  D <- items$D
  z0 <- as.numeric(items$A %*% theta)
  fw <- numeric(length(items$type))
  for (j in seq_along(items$type)) {
    dj <- items$d[[j]]
    if (items$type[j] == "dich") {
      s <- stats::plogis(z0[j] + dj)
      gj <- items$g[j]
      P <- min(max(gj + (1 - gj) * s, 1e-12), 1 - 1e-12)
      fw[j] <- ((1 - gj) * s * (1 - s))^2 / (P * (1 - P))
    } else if (items$type[j] == "grm") {
      cs <- c(1, stats::plogis(z0[j] + dj), 0)
      w <- cs * (1 - cs)
      P <- pmax(cs[-length(cs)] - cs[-1], 1e-12)
      fw[j] <- sum((w[-length(w)] - w[-1])^2 / P)
    } else {
      K <- length(dj)
      eta <- c(0, cumsum(z0[j] + dj)); eta <- eta - max(eta)
      P <- exp(eta) / sum(exp(eta))
      cats <- 0:K
      fw[j] <- sum(cats^2 * P) - sum(cats * P)^2
    }
  }
  crossprod(items$A * fw, items$A)
}

# Category probabilities for simulation: returns list of probability vectors
.cat_probs <- function(items, theta) {
  z0 <- as.numeric(items$A %*% theta)
  lapply(seq_along(items$type), function(j) {
    dj <- items$d[[j]]
    if (items$type[j] == "dich") {
      p <- items$g[j] + (1 - items$g[j]) * stats::plogis(z0[j] + dj)
      c(1 - p, p)
    } else if (items$type[j] == "grm") {
      cs <- c(1, stats::plogis(z0[j] + dj), 0)
      pmax(cs[-length(cs)] - cs[-1], 0)
    } else {
      eta <- c(0, cumsum(z0[j] + dj)); eta <- eta - max(eta)
      exp(eta) / sum(exp(eta))
    }
  })
}

#' Test information
#'
#' Expected (Fisher) test information of an item set at one or more trait
#' values. For a unidimensional item set the result is a numeric vector; for
#' a multidimensional set, a list of information matrices.
#'
#' @param items An item set from \code{\link{ic_items}} or a data frame of
#'   item parameters.
#' @param theta A numeric vector of trait values (unidimensional) or a matrix
#'   with one row per trait vector.
#' @return Test information values.
#' @examples
#' it <- ic_items(data.frame(a = rep(1.2, 10), b = seq(-2, 2, length.out = 10)))
#' ic_test_info(it, c(-1, 0, 1))
#' @export
ic_test_info <- function(items, theta) {
  items <- ic_items(items)
  if (items$D == 1) {
    theta <- as.numeric(theta)
    return(vapply(theta, function(t) as.numeric(.test_info(items, t)), numeric(1)))
  }
  theta <- matrix(theta, ncol = items$D)
  lapply(seq_len(nrow(theta)), function(i) .test_info(items, theta[i, ]))
}
