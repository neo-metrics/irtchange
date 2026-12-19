#' Prepare an item parameter table
#'
#' Converts a data frame of calibrated item parameters into the internal form
#' used by all other functions. Two layouts are accepted.
#'
#' \strong{IRT (difficulty) layout}, unidimensional only: column \code{a}
#' (slope, default 1 when absent), \code{b} for dichotomous items or
#' \code{b1}, \code{b2}, ... for polytomous items, and optional \code{c}
#' (lower asymptote).
#'
#' \strong{Slope-intercept layout}, uni- or multidimensional: columns
#' \code{a1}, \code{a2}, ... (one per dimension), \code{d} for dichotomous
#' items or \code{d1}, \code{d2}, ... for polytomous items, and optional
#' \code{g} (lower asymptote). This matches the column names that
#' \code{coef(mod, simplify = TRUE)$items} returns in the \pkg{mirt} package
#' for dichotomous and graded items.
#'
#' The column \code{model} gives the item type: \code{"1PL"}, \code{"Rasch"},
#' \code{"2PL"}, \code{"3PL"} (all dichotomous), \code{"GRM"} (graded
#' response) or \code{"GPCM"} (generalized partial credit). When it is absent,
#' items with one location parameter are treated as dichotomous and items with
#' several as graded.
#'
#' Models use the logistic metric without the 1.702 constant. With
#' \eqn{z = a'\theta + d}, a dichotomous item has
#' \eqn{P(X=1) = g + (1-g)/(1+\exp(-z))}. A graded item with intercepts
#' \eqn{d_1 > d_2 > \dots > d_K} has cumulative probabilities
#' \eqn{P(X \ge k) = 1/(1+\exp(-(a'\theta + d_k)))}. A generalized partial
#' credit item has \eqn{P(X=k) \propto \exp\{\sum_{v \le k}(a'\theta + d_v)\}},
#' where the \eqn{d_v} are step intercepts (not cumulative). In the IRT layout
#' \eqn{d = -ab}, so \code{b1}, \code{b2}, ... are the category boundaries of a
#' graded item or the step difficulties of a partial credit item.
#'
#' @param pars A data frame of item parameters, one row per item.
#' @param model Optional character vector of item types, recycled to the
#'   number of items; overrides a \code{model} column.
#' @param names Optional item names; default row names of \code{pars} or
#'   \code{item1}, \code{item2}, ...
#' @return An object of class \code{"ic_items"}.
#' @examples
#' it <- ic_items(data.frame(a = c(1, 1.5), b = c(-0.5, 0.8)))
#' it
#' @export
ic_items <- function(pars, model = NULL, names = NULL) {
  if (inherits(pars, "ic_items")) return(pars)
  pars <- as.data.frame(pars)
  J <- nrow(pars)
  if (J < 1) stop("'pars' has no rows.")
  cn <- colnames(pars)
  if (is.null(names)) {
    rn <- rownames(pars)
    names <- if (!is.null(rn) && !all(rn == as.character(seq_len(J)))) rn else
      paste0("item", seq_len(J))
  }
  if (length(names) != J) stop("'names' must have one entry per item.")
  if (is.null(model)) {
    model <- if ("model" %in% cn) as.character(pars$model) else rep(NA_character_, J)
  }
  model <- rep_len(as.character(model), J)

  num_cols <- function(prefix) {
    hit <- grep(paste0("^", prefix, "[0-9]+$"), cn, value = TRUE)
    hit[order(as.integer(sub(prefix, "", hit)))]
  }
  a_cols <- num_cols("a")
  slope_int <- length(a_cols) > 0
  if (slope_int) {
    A <- as.matrix(pars[, a_cols, drop = FALSE])
    loc_cols <- if ("d" %in% cn) "d" else num_cols("d")
    if (length(loc_cols) == 0) stop("Slope-intercept layout needs a 'd' or 'd1', 'd2', ... column.")
    L <- as.matrix(pars[, loc_cols, drop = FALSE])
    g <- if ("g" %in% cn) pars$g else rep(0, J)
  } else {
    a <- if ("a" %in% cn) pars$a else rep(1, J)
    loc_cols <- if ("b" %in% cn) "b" else num_cols("b")
    if (length(loc_cols) == 0) stop("Item parameters need columns 'a1'/'d' or 'a'/'b' (see ?ic_items).")
    B <- as.matrix(pars[, loc_cols, drop = FALSE])
    A <- matrix(a, ncol = 1)
    L <- -B * a
    g <- if ("c" %in% cn) pars$c else rep(0, J)
  }
  A[is.na(A)] <- 0
  g[is.na(g)] <- 0
  storage.mode(A) <- "double"
  D <- ncol(A)
  colnames(A) <- paste0("a", seq_len(D))
  intercepts <- lapply(seq_len(J), function(j) {
    v <- as.numeric(L[j, ])
    v[!is.na(v)]
  })
  K <- vapply(intercepts, length, integer(1))
  if (any(K < 1)) stop("Every item needs at least one location parameter.")

  type <- character(J)
  for (j in seq_len(J)) {
    m <- toupper(model[j])
    if (is.na(m)) m <- if (K[j] == 1) "2PL" else "GRM"
    if (m %in% c("1PL", "RASCH", "2PL", "3PL", "DICH")) {
      if (K[j] != 1) stop(sprintf("Item %s: a dichotomous item needs exactly one location parameter.", names[j]))
      type[j] <- "dich"
    } else if (m %in% c("GRM", "GRADED")) {
      if (K[j] > 1 && any(diff(intercepts[[j]]) >= 0))
        stop(sprintf("Item %s: graded intercepts must decrease (b thresholds must increase).", names[j]))
      type[j] <- "grm"
    } else if (m %in% c("GPCM", "PCM", "GPC")) {
      type[j] <- "gpcm"
    } else {
      stop(sprintf("Unknown item model '%s' for item %s.", model[j], names[j]))
    }
  }
  if (any(g[type != "dich"] != 0)) stop("A lower asymptote is only allowed for dichotomous items.")
  if (any(g < 0 | g >= 1)) stop("Lower asymptotes must lie in [0, 1).")
  if (any(rowSums(abs(A)) == 0)) stop("Every item needs a nonzero slope.")

  structure(list(A = A, d = intercepts, g = as.numeric(g), type = type,
                 ncat = K + 1L, names = names, D = D),
            class = "ic_items")
}

#' @export
print.ic_items <- function(x, ...) {
  tab <- table(factor(x$type, levels = c("dich", "grm", "gpcm"),
                      labels = c("dichotomous", "graded", "partial credit")))
  cat(sprintf("Item set: %d items, %d dimension%s\n", length(x$type), x$D,
              if (x$D > 1) "s" else ""))
  for (nm in names(tab)) if (tab[[nm]] > 0) cat(sprintf("  %s: %d\n", nm, tab[[nm]]))
  invisible(x)
}

# Subset an item set by index
.items_subset <- function(items, idx) {
  items$A <- items$A[idx, , drop = FALSE]
  items$d <- items$d[idx]
  items$g <- items$g[idx]
  items$type <- items$type[idx]
  items$ncat <- items$ncat[idx]
  items$names <- items$names[idx]
  items
}

# Stack item sets (same dimensionality)
.items_stack <- function(list_items) {
  out <- list_items[[1]]
  if (length(list_items) > 1) {
    for (k in 2:length(list_items)) {
      it <- list_items[[k]]
      out$A <- rbind(out$A, it$A)
      out$d <- c(out$d, it$d)
      out$g <- c(out$g, it$g)
      out$type <- c(out$type, it$type)
      out$ncat <- c(out$ncat, it$ncat)
      out$names <- c(out$names, it$names)
    }
  }
  out
}
