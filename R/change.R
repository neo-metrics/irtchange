#' Test individual change between testing occasions
#'
#' For each person, tests the null hypothesis that the latent trait is the
#' same on all occasions (\eqn{\theta_1 = \theta_2 = \dots = \theta_T}),
#' using calibrated item parameters that are treated as known.
#'
#' Three tests are available (Finkelman et al., 2010; Wang & Weiss, 2018):
#' \describe{
#'   \item{\code{"wald"}}{The Wald (Z) test. It contrasts the separate
#'     estimates \eqn{\hat\theta_t}. Their covariance is the inverse test
#'     information of each occasion's items, evaluated at the pooled estimate
#'     (\code{info_at = "pooled"}, as in Wang & Weiss, 2018) or at each
#'     separate estimate (\code{info_at = "separate"}, as in the IRT reliable
#'     change index). With one dimension and two occasions it equals the
#'     squared Z statistic.}
#'   \item{\code{"lr"}}{The likelihood ratio test:
#'     \eqn{2\{\sum_t \log L_t(\hat\theta_t) - \sum_t \log L_t(\hat\theta_p)\}},
#'     where \eqn{\hat\theta_p} is the pooled estimate from all responses.}
#'   \item{\code{"score"}}{The score test (the score ratio index of
#'     Finkelman et al., 2010, in its multivariate form):
#'     \eqn{\sum_t s_t(\hat\theta_p)' I_t(\hat\theta_p)^{-1} s_t(\hat\theta_p)},
#'     with \eqn{s_t} the gradient of occasion \eqn{t}'s log-likelihood.
#'     It needs only the pooled estimate.}
#' }
#' Each statistic is referred to a chi-square distribution with
#' \eqn{(T-1)D} degrees of freedom, or, with \code{p_method = "bootstrap"},
#' to a parametric bootstrap distribution: responses are simulated from the
#' pooled estimate on the items each person actually answered, and the
#' statistics are recomputed.
#'
#' When there is more than one dimension or more than two occasions, a
#' follow-up table (\code{$followup}) gives a Z test for every pair of
#' occasions and every dimension, with p-values adjusted within each person
#' (Wang & Weiss, 2018, used Bonferroni and Benjamini-Hochberg corrections).
#'
#' @param items An item set (\code{\link{ic_items}} or a data frame of item
#'   parameters) used on every occasion, or a list with one item set per
#'   occasion. Item sets may differ in length and content but must have the
#'   same number of dimensions.
#' @param resp A list with one response matrix per occasion (persons in
#'   rows, in the same order on every occasion; items in columns, in the
#'   order of that occasion's item set). \code{NA} marks an item the person
#'   did not take.
#' @param tests Which tests to compute; any of \code{"wald"}, \code{"lr"},
#'   \code{"score"}.
#' @param estimator \code{"ML"} (default) or \code{"MAP"} trait estimates.
#'   The likelihood ratio and score tests are defined for ML; MAP is offered
#'   for comparison.
#' @param extreme Handling of ML estimates that are infinite (see
#'   \code{\link{ic_theta}}); such cases are flagged in the output.
#' @param info_at Where the Wald test evaluates the information:
#'   \code{"pooled"} (default) or \code{"separate"}.
#' @param p_method \code{"asymptotic"} (chi-square, default) or
#'   \code{"bootstrap"}.
#' @param n_boot Number of bootstrap replicates per person (default 199).
#' @param alpha Significance level for the decision columns.
#' @param p_adjust Adjustment of the omnibus p-values across persons, passed
#'   to \code{\link[stats]{p.adjust}} (default \code{"none"}).
#' @param followup_adjust Adjustment of the follow-up Z tests within each
#'   person (default \code{"BH"}).
#' @param prior_cov Prior covariance for MAP estimates (default identity).
#' @param bound Largest absolute trait value allowed (default 6).
#' @param ids Optional person identifiers.
#' @param seed Optional random seed (used by the bootstrap).
#' @return An object of class \code{"ic_change"}: a list with
#'   \code{results} (one row per person: estimates, standard errors,
#'   statistics, p-values, decisions), \code{followup} (or \code{NULL}) and
#'   the settings.
#' @references
#' Finkelman, M. D., Weiss, D. J., & Kim-Kang, G. (2010). Item selection and
#' hypothesis testing for the adaptive measurement of change. \emph{Applied
#' Psychological Measurement, 34}(4), 238-254.
#' \doi{10.1177/0146621609344844}
#'
#' Wang, C., & Weiss, D. J. (2018). Multivariate hypothesis testing methods
#' for evaluating significant individual change. \emph{Applied Psychological
#' Measurement, 42}(3), 221-239. \doi{10.1177/0146621617726787}
#' @examples
#' set.seed(1)
#' it <- ic_items(data.frame(a = runif(20, 0.8, 2), b = rnorm(20)))
#' theta1 <- c(-1, 0, 0, 1)
#' theta2 <- theta1 + c(0, 0, 1.5, -1.5)
#' pre  <- ic_simulate(it, theta1, seed = 2)
#' post <- ic_simulate(it, theta2, seed = 3)
#' fit <- ic_change(it, list(pre, post))
#' fit
#' summary(fit)
#' @export
ic_change <- function(items, resp, tests = c("wald", "lr", "score"),
                      estimator = c("ML", "MAP"), extreme = c("MAP", "bound"),
                      info_at = c("pooled", "separate"),
                      p_method = c("asymptotic", "bootstrap"), n_boot = 199,
                      alpha = 0.05, p_adjust = "none", followup_adjust = "BH",
                      prior_cov = NULL, bound = 6, ids = NULL, seed = NULL) {
  estimator <- match.arg(estimator)
  extreme <- match.arg(extreme)
  info_at <- match.arg(info_at)
  p_method <- match.arg(p_method)
  tests <- match.arg(tests, c("wald", "lr", "score"), several.ok = TRUE)
  if (!is.list(resp) || is.data.frame(resp))
    stop("'resp' must be a list with one response matrix per occasion.")
  nT <- length(resp)
  if (nT < 2) stop("At least two occasions are needed.")
  item_list <- if (inherits(items, "ic_items") || is.data.frame(items)) {
    rep(list(ic_items(items)), nT)
  } else {
    if (length(items) != nT) stop("Give one item set per occasion, or a single item set.")
    lapply(items, ic_items)
  }
  D <- item_list[[1]]$D
  if (any(vapply(item_list, function(x) x$D, numeric(1)) != D))
    stop("All item sets must have the same number of dimensions.")
  resp <- lapply(seq_len(nT), function(t) .check_resp(item_list[[t]], resp[[t]]))
  N <- nrow(resp[[1]])
  if (any(vapply(resp, nrow, numeric(1)) != N))
    stop("Every occasion must have the same persons (rows).")
  if (is.null(prior_cov)) prior_cov <- diag(D)
  if (!is.null(seed)) set.seed(seed)
  if (is.null(ids)) ids <- if (!is.null(rownames(resp[[1]]))) rownames(resp[[1]]) else seq_len(N)

  settings <- list(tests = tests, estimator = estimator, extreme = extreme,
                   info_at = info_at, p_method = p_method, n_boot = n_boot,
                   alpha = alpha, p_adjust = p_adjust,
                   followup_adjust = followup_adjust, prior_cov = prior_cov,
                   bound = bound, n_occasions = nT, n_dims = D)

  rows <- vector("list", N)
  fu <- vector("list", N)
  for (i in seq_len(N)) {
    pd <- .person_data(item_list, resp, i)
    if (is.null(pd)) { rows[[i]] <- NULL; next }
    obs <- .change_stats(pd, settings)
    p <- stats::setNames(rep(NA_real_, 3), c("wald", "lr", "score"))
    df <- (nT - 1) * D
    for (tt in tests) p[tt] <- stats::pchisq(obs$stat[tt], df, lower.tail = FALSE)
    if (p_method == "bootstrap") {
      bs <- matrix(NA_real_, n_boot, 3, dimnames = list(NULL, c("wald", "lr", "score")))
      for (b in seq_len(n_boot)) {
        sim <- pd
        sim$x <- lapply(seq_len(nT), function(t) .draw(pd$items[[t]], obs$theta_p))
        bs[b, ] <- .change_stats(sim, settings)$stat
      }
      for (tt in tests) p[tt] <- (1 + sum(bs[, tt] >= obs$stat[tt] - 1e-10, na.rm = TRUE)) /
          (1 + sum(!is.na(bs[, tt])))
    }
    row <- list(id = ids[i])
    for (t in seq_len(nT)) for (k in seq_len(D)) {
      row[[.nm("theta", t, k, D)]] <- obs$theta[[t]][k]
      row[[.nm("se", t, k, D)]] <- obs$se[[t]][k]
    }
    for (k in seq_len(D)) row[[if (D == 1) "theta_pooled" else paste0("theta_pooled_d", k)]] <- obs$theta_p[k]
    row$n_items <- paste(vapply(pd$x, length, integer(1)), collapse = "/")
    row$extreme <- obs$extreme
    for (tt in tests) {
      row[[paste0("stat_", tt)]] <- obs$stat[[tt]]
      row[[paste0("p_", tt)]] <- p[[tt]]
    }
    if (D == 1 && nT == 2) {
      row$change <- obs$theta[[2]] - obs$theta[[1]]
      row$z <- obs$z
    }
    rows[[i]] <- row
    if (!is.null(obs$followup)) fu[[i]] <- cbind(id = ids[i], obs$followup)
  }
  keep <- !vapply(rows, is.null, logical(1))
  res <- do.call(rbind, lapply(rows[keep], function(r) as.data.frame(r, stringsAsFactors = FALSE)))
  for (tt in tests) {
    pc <- paste0("p_", tt)
    if (p_adjust != "none") res[[pc]] <- stats::p.adjust(res[[pc]], p_adjust)
    sig <- res[[pc]] <= alpha
    dec <- ifelse(sig, "changed", "no change")
    if (D == 1 && nT == 2) dec[sig] <- ifelse(res$change[sig] > 0, "increase", "decrease")
    res[[paste0("decision_", tt)]] <- dec
  }
  rownames(res) <- NULL
  followup <- if (any(!vapply(fu, is.null, logical(1)))) {
    out <- do.call(rbind, fu[!vapply(fu, is.null, logical(1))])
    rownames(out) <- NULL
    out
  } else NULL
  if (sum(!keep) > 0)
    warning(sum(!keep), " person(s) skipped: no answered items on at least one occasion.")
  structure(list(results = res, followup = followup, settings = settings,
                 skipped = ids[!keep]), class = "ic_change")
}

.nm <- function(prefix, t, k, D) {
  if (D == 1) paste0(prefix, "_t", t) else paste0(prefix, "_t", t, "_d", k)
}

# Extract one person's answered items and responses for each occasion
.person_data <- function(item_list, resp, i) {
  nT <- length(resp)
  its <- vector("list", nT); xs <- vector("list", nT)
  for (t in seq_len(nT)) {
    r <- resp[[t]][i, ]
    ok <- which(!is.na(r))
    if (length(ok) == 0) return(NULL)
    its[[t]] <- .items_subset(item_list[[t]], ok)
    xs[[t]] <- as.numeric(r[ok])
  }
  list(items = its, x = xs)
}

# Simulate one response vector at theta for an item set
.draw <- function(items, theta) {
  pr <- .cat_probs(items, theta)
  vapply(pr, function(p) sample.int(length(p), 1, prob = p) - 1, numeric(1))
}

# Compute all statistics for one person's data
.change_stats <- function(pd, s) {
  nT <- length(pd$x)
  D <- pd$items[[1]]$D
  ests <- lapply(seq_len(nT), function(t)
    .estimate_with_rule(pd$items[[t]], pd$x[[t]], s$estimator, s$extreme, s$prior_cov, s$bound))
  pooled_items <- .items_stack(pd$items)
  pooled_x <- unlist(pd$x)
  ep <- .estimate_with_rule(pooled_items, pooled_x, s$estimator, s$extreme, s$prior_cov, s$bound)
  thp <- ep$theta
  Ip <- lapply(seq_len(nT), function(t) .test_info(pd$items[[t]], thp))
  Is <- lapply(seq_len(nT), function(t) .test_info(pd$items[[t]], ests[[t]]$theta))
  inv <- function(M) tryCatch(solve(M), error = function(e) MASS_ginv(M))
  Vw <- lapply(if (s$info_at == "pooled") Ip else Is, inv)
  th <- lapply(ests, `[[`, "theta")
  se <- lapply(Is, function(M) sqrt(pmax(diag(inv(M)), 0)))
  stat <- stats::setNames(rep(NA_real_, 3), c("wald", "lr", "score"))

  # Wald: contrasts theta_t - theta_1, t = 2..T
  C <- matrix(0, (nT - 1) * D, nT * D)
  for (t in 2:nT) for (k in seq_len(D)) {
    C[(t - 2) * D + k, k] <- -1
    C[(t - 2) * D + k, (t - 1) * D + k] <- 1
  }
  V <- matrix(0, nT * D, nT * D)
  for (t in seq_len(nT)) {
    idx <- (t - 1) * D + seq_len(D)
    V[idx, idx] <- Vw[[t]]
  }
  delta <- C %*% unlist(th)
  if ("wald" %in% s$tests) stat["wald"] <- as.numeric(t(delta) %*% inv(C %*% V %*% t(C)) %*% delta)

  if (any(c("lr", "score") %in% s$tests)) {
    parts_p <- lapply(seq_len(nT), function(t) .ll_parts(pd$items[[t]], pd$x[[t]], thp))
    if ("lr" %in% s$tests) {
      ll_sep <- sum(vapply(seq_len(nT), function(t)
        .ll_parts(pd$items[[t]], pd$x[[t]], th[[t]], "ll")$ll, numeric(1)))
      ll_pool <- sum(vapply(parts_p, `[[`, numeric(1), "ll"))
      stat["lr"] <- max(0, 2 * (ll_sep - ll_pool))
    }
    if ("score" %in% s$tests) {
      stat["score"] <- sum(vapply(seq_len(nT), function(t) {
        g <- parts_p[[t]]$grad
        as.numeric(t(g) %*% inv(Ip[[t]]) %*% g)
      }, numeric(1)))
    }
  }
  z <- NA_real_
  if (D == 1 && nT == 2) z <- as.numeric(delta) / sqrt(as.numeric(Vw[[1]]) + as.numeric(Vw[[2]]))

  followup <- NULL
  if (D > 1 || nT > 2) {
    prs <- utils::combn(nT, 2)
    fl <- list()
    for (q in seq_len(ncol(prs))) {
      a <- prs[1, q]; b <- prs[2, q]
      for (k in seq_len(D)) {
        dk <- th[[b]][k] - th[[a]][k]
        sek <- sqrt(Vw[[a]][k, k] + Vw[[b]][k, k])
        fl[[length(fl) + 1]] <- data.frame(from = a, to = b, dimension = k,
                                           change = dk, se = sek, z = dk / sek)
      }
    }
    followup <- do.call(rbind, fl)
    followup$p <- 2 * stats::pnorm(-abs(followup$z))
    followup$p_adj <- stats::p.adjust(followup$p, s$followup_adjust)
  }
  list(theta = th, se = se, theta_p = thp, stat = stat, z = z,
       extreme = any(vapply(c(ests, list(ep)), `[[`, logical(1), "extreme")),
       followup = followup)
}
