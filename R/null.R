#' Simulate how careful persons would score
#'
#' Simulates persons who answer according to a model of your questionnaire and computes their
#' indices. [cut_bootstrap()] takes its cut-offs from these scores, so that only a small, chosen
#' share of careful persons is flagged \bibcitep{hong2020}.
#'
#' @param x Object from [cier_prepare()].
#' @param index As in [cier_score()]. By default, all that can be computed. There is no null
#'   distribution for `time`, because the model says nothing about response times.
#' @param by What to compute scores for: one or more of `"person"`, `"scale"` and `"third"`.
#' @param n_sim Number of persons to simulate. It is rounded up to whole data sets of the size of
#'   yours, because `person_total` depends on the item means of the sample.
#' @param cor Item x item matrix with the correlations of the normal variables behind the raw
#'   answers. By default, polychoric correlations \bibcitep{olsson1979}.
#' @param seed Whole number that makes the result reproducible. By default, R's current random
#'   numbers are used.
#'
#' @details
#' The model assumes a normal variable behind each item, cut into the answer options. It
#' reproduces the correlations and answer frequencies of your data. These include the careless
#' persons, so the more there are, the less unusual they look. Correlations that cannot occur
#' together, as they can result in small samples, are adjusted, and a message says by how much.
#'
#' If some answers are rare and the sample is small, the estimated correlation of two items can end
#' at the limit of -.9999 or .9999. A message says for how many pairs. The more there are, the less
#' the simulated persons resemble yours. An item that is in the data twice also gives such a pair.
#'
#' Items with very many answer options, such as sliders, need a lot of computing time, unless you
#' give `cor`.
#'
#' If persons saw the items in different orders or left out answers, every simulated person takes
#' over the order and the gaps of a person drawn at random from your data. The cut-off is the same
#' for everybody, so persons with many gaps are flagged too often: when 30% of simulated careful
#' persons skipped 2 to 20 of 24 items, `alpha = .05` flagged 3% of all, but 17% with 12 or more.
#'
#' @return An object of class `cier_null`, a list with
#'   * `scores`: for each level in `by`, a simulated person x block x index array.
#'   * `n_items`: for each level, the number of items per block, named by block.
#'   * `n`: number of persons per simulated data set.
#'   * `items`: list with the name, scale, keying and position of each item.
#'   * `n_at_limit`: number of item pairs with an estimated correlation at the limit; `NA` if you
#'     gave `cor`, because nothing was estimated.
#' @references \bibshow{*}
#' @seealso [cut_bootstrap()]
#' @export
#' @examples
#' bfi <- bfi_careless[, 1:44]
#' reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
#' x <- cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
#' null <- cier_null(x, by = c("person", "scale"), seed = 1)
#' null
#' s <- cier_score(x, seed = 1)
#' cier_flag(cier_find_cutoff(s, cut_bootstrap(null)))
#'
#' # Per scale; persons exactly at the cut-off are flagged at random, hence the seed
#' s <- cier_score(x, by = "scale")
#' cier_flag(cier_find_cutoff(s, cut_bootstrap(null), seed = 1))
cier_null <- function(x, index = NULL, by = c("person", "scale", "third"), n_sim = 10000,
                      cor = NULL, seed = NULL) {
  call <- rlang::current_env()
  check_class(x, "cier_data", "cier_prepare", call)
  by <- unique(rlang::arg_match(by, multiple = TRUE))
  if (!rlang::is_integerish(n_sim, n = 1L, finite = TRUE) || n_sim < 2) {
    cier_abort("cier_error_input", "{.arg n_sim} must be a whole number of at least 2.",
               data = list(arg = "n_sim"), call = call)
  }
  check_seed(seed, call)
  index <- split_index(index, call)
  levels <- null_levels(x, index, by, call)
  estimated <- is.null(cor)
  cor <- if (estimated) polychoric(x$responses, call) else check_cor(cor, x, call)
  n_at_limit <- if (estimated) count_at_limit(cor) else NA_integer_
  cor <- smooth_cor(cor)
  scores <- with_local_seed(seed, function() {
    score_null(simulate_null(x, cor, n_sim), levels, index$own)
  })
  structure(list(scores = scores, n_items = lapply(rlang::set_names(names(levels)), block_sizes, x),
                 n = nrow(x$responses), items = describe_items(x), n_at_limit = n_at_limit),
            class = "cier_null")
}

# For each level the indices to compute. Levels without any are left out.
null_levels <- function(x, index, by, call) {
  if ("time" %in% index$asked) {
    cier_abort("cier_error_input", c(
      "There is no null distribution for {.val time}.",
      i = "Use {.fn cut_convention} or {.fn cut_share} for it."
    ), data = list(arg = "index"), call = call)
  }
  reasons <- lapply(rlang::set_names(by), function(level) {
    all <- index_reasons(x, level, index$own)
    check_index_names(index$asked, names(all), call)
    all[index$asked %||% setdiff(names(all), "time")]
  })
  levels <- lapply(reasons, function(why) names(why)[is.na(why)])
  empty <- lengths(levels) == 0L
  why <- unlist(lapply(names(reasons), function(level) {
    r <- reasons[[level]][!is.na(reasons[[level]])]
    if (empty[[level]]) {
      paste0("per ", level, ": ", paste(unique(r), collapse = "; "))
    } else if (!is.null(index$asked)) {
      paste0(names(r), " per ", level, ": ", r, recycle0 = TRUE)
    }
  }))
  if (all(empty)) {
    cier_abort("cier_error_no_index", c("No index can be computed.", why_bullets(why)),
               data = list(reasons = why), call = call)
  }
  if (length(why) > 0L) {
    cier_inform("cier_message_null", c("Not simulated:", why_bullets(why)),
                data = list(reasons = why))
  }
  levels[!empty]
}

# A list of `cier_data` objects as large as the sample.
simulate_null <- function(x, cor, n_sim) {
  n <- nrow(x$responses)
  n_items <- ncol(x$responses)
  n_sim <- ceiling(n_sim / n) * n
  latent <- matrix(stats::rnorm(n_sim * n_items), n_sim) %*% chol(cor)
  responses <- matrix(0L, n_sim, n_items, dimnames = list(NULL, colnames(x$responses)))
  for (j in seq_len(n_items)) {
    frequency <- table(x$responses[, j])
    limits <- stats::qnorm(cumsum(frequency)[-length(frequency)] / sum(frequency))
    responses[, j] <- as.integer(names(frequency))[findInterval(latent[, j], limits) + 1L]
  }
  position <- x$order$position
  gaps <- is.na(x$responses)
  if (is.matrix(position) || any(gaps)) {
    # Sorted first, so that the draw does not depend on the order of the rows.
    sorted <- do.call(order, unname(as.data.frame(cbind(gaps, if (is.matrix(position)) position))))
    drawn <- sorted[sample.int(n, n_sim, replace = TRUE)]
    responses[gaps[drawn, ]] <- NA
    if (is.matrix(position)) {
      position <- position[drawn, , drop = FALSE]
    }
  }
  lapply(seq_len(n_sim / n), function(k) {
    rows <- (k - 1) * n + seq_len(n)
    x$responses <- responses[rows, , drop = FALSE]
    if (is.matrix(position)) {
      x$order$position <- position[rows, , drop = FALSE]
    }
    x
  })
}

score_null <- function(samples, levels, own) {
  n <- nrow(samples[[1L]]$responses)
  lapply(rlang::set_names(names(levels)), function(by) {
    index <- levels[[by]]
    n_blocks <- length(block_sizes(by, samples[[1L]]))
    out <- array(NA_real_, c(n * length(samples), n_blocks, length(index)),
                 dimnames = list(NULL, NULL, index))
    for (k in seq_along(samples)) {
      x <- samples[[k]]
      scores <- compute_indices(x, item_blocks(x, by), index, by, seed = NULL, own = own)
      out[(k - 1) * n + seq_len(n), , ] <- unlist(lapply(scores, `[[`, "value"), use.names = FALSE)
    }
    # As in cier_find_cutoff(), so that floating-point noise breaks no ties.
    round(out, 10L)
  })
}

# Number of items per block, named by block.
block_sizes <- function(by, x) {
  n_items <- ncol(x$responses)
  scales <- unique(x$scales)
  switch(by, person = c("1" = n_items),
         scale = stats::setNames(tabulate(match(x$scales, scales)), scales),
         third = stats::setNames(tabulate(thirds(n_items), 3L), 1:3))
}

polychoric <- function(responses, call) {
  codes <- apply(responses, 2L, function(v) match(v, sort(unique(v))))
  dim(codes) <- dim(responses)
  n_categories <- apply(responses, 2L, function(v) length(unique(v[!is.na(v)])))
  out <- polychoric_cpp(codes, n_categories)
  if (anyNA(out)) {
    cier_abort("cier_error_polychoric", c(
      "The correlations of some items cannot be estimated, because nobody answered both.",
      i = "Leave out items that few persons answered, or give {.arg cor}."
    ), call = call)
  }
  out
}

# `largest` in src/polychoric.h; the search for the maximum stops up to 1e-6 before it.
count_at_limit <- function(cor) {
  r <- cor[upper.tri(cor)]
  n <- sum(abs(r) > .9999 - 1e-6)
  if (n > 0L) {
    cier_inform("cier_message_null", c(
      "!" = "The estimated correlation of {n} of {length(r)} item pair{?s} is at the limit of \\
             -.9999 or .9999.",
      i = "With rare answers in a small sample, such estimates are unreliable: the more there \\
           are, the less the simulated persons resemble yours. You can give other correlations \\
           as {.arg cor}.",
      i = "An item that is in the data twice also gives such a pair. Leave one of them out."
    ), data = list(n_at_limit = n))
  }
  n
}

check_cor <- function(cor, x, call) {
  items <- colnames(x$responses)
  if (is.matrix(cor) && is.numeric(cor) && all(dim(cor) == length(items))) {
    # Names of one side, e.g. from a file, hold for the other as well.
    dimnames(cor) <- list(rownames(cor) %||% colnames(cor), colnames(cor) %||% rownames(cor))
    cor <- align_items(t(align_items(cor, items, "cor", call)), items, "cor", call)
    cor <- unname(cor)
    if (all(is.finite(cor)) && isSymmetric(cor) && all(abs(cor) <= 1 + 1e-8) &&
          all(abs(diag(cor) - 1) < 1e-8)) {
      return(cor)
    }
  }
  cier_abort("cier_error_input", "{.arg cor} must be a correlation matrix of the \\
             {length(items)} items, without missing values.",
             data = list(arg = "cor"), call = call)
}

# Correlations estimated pair by pair need not form a possible matrix.
smooth_cor <- function(cor, smallest = 1e-6) {
  e <- eigen(cor, symmetric = TRUE)
  if (min(e$values) >= smallest) {
    return(cor)
  }
  smooth <- stats::cov2cor(e$vectors %*% (pmax(e$values, smallest) * t(e$vectors)))
  change <- format(max(abs(smooth - cor)), digits = 1L)
  cier_inform("cier_message_null", c(
    i = "The correlations between the items contradicted each other and were changed by up to \\
         {change}."
  ), data = list(cor = smooth))
  smooth
}

#' @export
print.cier_null <- function(x, ...) {
  n_sim <- dim(x$scores[[1L]])[1L]
  cat("<cier_null> ", n_sim, " simulated persons in data sets of ", x$n, "\n", sep = "")
  for (by in names(x$scores)) {
    cat("  ", formatC(paste0(by, ":"), width = -8L),
        paste(dimnames(x$scores[[by]])[[3L]], collapse = ", "), "\n", sep = "")
  }
  cat("\nUse it in cut_bootstrap().\n")
  invisible(x)
}
