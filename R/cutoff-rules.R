#' Rules for flagging
#'
#' Each function describes one rule: which scores to look at, and where to cut them. Pass the
#' rule, or a named list of rules, to [cier_find_cutoff()].
#'
#' @param share Share of the scores to flag, between 0 and 1. By default .025 for each of the two
#'   composites, .05 for a single index.
#' @param index What to cut:
#'   * `"composites"`: the two composites (see Details). Persons beyond either cut-off are flagged.
#'   * The name of one index, e.g. `"longstring"`.
#'   * `"each"`: every index is a rule of its own.
#'
#'   For `cut_convention()` and `cut_bootstrap()`, the default combines all indices that have a
#'   conventional cut-off or simulated scores: persons beyond at least one cut-off are flagged.
#'   `cut_bootstrap()` also takes several names.
#' @param k Number of standard deviations above the mean.
#' @param ... One threshold per index, named by the index, e.g. `longstring = 10, time = 1`. Your
#'   own indices from [cier_index()] work as well, the composites do not.
#' @param null Simulated scores from [cier_null()], for the same object from [cier_prepare()].
#' @param alpha Share of careful persons that may be flagged.
#'
#' @details
#' Relative to the sample, for persons, scales and thirds:
#' * `cut_share()` flags a fixed share of the most suspicious scores. Everybody with the same
#'   score as the last one flagged is flagged too, so the share can become larger. If that would
#'   be everybody, the rule is not evaluated.
#' * `cut_elbow()` sorts the scores and cuts where the curve is farthest below the straight line
#'   between its ends, as in the web application of \bibcitet{biemann2025}, who call it kneedle.
#' * `cut_kneedle()` smooths the sorted scores and cuts at the first bend, seen from the
#'   suspicious end \bibcitep{satopaa2011}. Without a clear bend, nobody is flagged.
#'
#' `cut_elbow()` and `cut_kneedle()` flag only scores beyond the cut-off. If many persons share the
#' most suspicious score, e.g. because they gave the same answer throughout, the bend can lie
#' among them, and then none of them is flagged. `cut_share()` flags somebody whenever it is
#' evaluated, and `cut_elbow()` nearly always, also in samples without careless responding.
#'
#' Relative to simulated careful persons, for persons, scales and thirds:
#' * `cut_bootstrap()` flags scores that at most the share `alpha` of the simulated persons
#'   exceeds \bibcitep{hong2020}. This holds for your careful persons as far as the model in
#'   [cier_null()] fits them. For persons with several scored indices, `alpha` is divided by their
#'   number. For scales and thirds, `alpha` is the share of careful persons with *any* flagged
#'   block: each index is standardised per block, and the largest z value of a person decides. On
#'   short scales many persons share this value. Those exactly at the cut-off are flagged at random,
#'   just often enough to reach `alpha`; the output says so. With 3 or 4 items per scale, the rule
#'   hardly tells careless from careful persons. With only 3 scales, `rpr` often takes its lowest
#'   value of -1 in careful persons as well and then flags nobody.
#'
#' For whole persons only, because the sources set them for whole questionnaires:
#' * `cut_convention()`: `longstring` of at least half the number of items
#'   \bibcitep{curran2016}, `person_total` below 0 \bibcitep{curran2016}, `rpr` below .30
#'   (Jackson's value for a single split into halves, reported by \bibcitet{johnson2005}), and
#'   `time` below 2 seconds per item (the rate that \bibcitet{huang2012} used per page). `irv`
#'   and `lazr` have none. \bibcitet{goldammer2024} advise against relying on .30 for `rpr`: in
#'   their simulations, the cut-off that flags 5% of careful persons lay between -.87 and .67,
#'   depending on the number and quality of the scales. `person_total` is below 0 for many careful
#'   persons if all items have similar means after reverse-scoring: in simulations (answers 1 to 5),
#'   for half of them with about equal means, for 3% (45 items) or 7% (25 items) with an SD of .3.
#' * `cut_mean_sd()`: `longstring` above the mean plus .4 standard deviations of the sample
#'   \bibcitep{yentes2020}.
#'
#' With your own thresholds, for persons, scales and thirds:
#' * `cut_fixed()` flags who reaches at least one of the thresholds: `longstring = 10` flags 10 and
#'   more, `time = 1` flags 1 second per item and less. For `longstring` in scales and thirds, use
#'   `cut_share()` instead.
#'
#' The composites are means of z-standardised indices, turned so that high values are
#' suspicious: *invariability* (`longstring`, `irv`, `lazr`) and *inconsistency* (`rpr`,
#' `person_total`). They are kept apart because random answers are inconspicuous on the first
#' and identical answers often cannot be scored on the second.
#'
#' @section Choosing a rule:
#' `cut_bootstrap()` limits how many careful persons are flagged, `cut_share()` flags a fixed share
#' of all, and the other rules can flag many careful persons. Percentage of 250 simulated careful
#' persons flagged (by person, 6 scales, answers 1 to 5, loadings .65, SD of the item means .4):
#'
#' | Rule | `cut_convention()` | `cut_mean_sd()` | `cut_elbow()` | `cut_kneedle()` | `cut_share()` |
#' |---|---|---|---|---|---|
#' | 24 items | 30 | 29 | 23 | 13 | 5 |
#' | 72 items | 7 | 24 | 21 | 13 | 5 |
#'
#' Per scale, more persons are affected: with 24 items, `cut_share()` flagged 7% of the scales, but
#' at least one scale of 36% of the persons. With `cut_elbow()`, it was 43% and 96%. Most rules
#' flag persons with many missing answers too often.
#'
#' Choose the rule before you look at your research results: `cut_bootstrap()` to lose few careful
#' persons, `cut_fixed()` if you can justify a threshold, e.g. by reading time, `cut_share()` for a
#' closer look at the most unusual persons. If nobody is flagged, some may still be careless.
#'
#' @return An object of class `cier_cut`.
#' @references \bibshow{*}
#' @seealso [cier_find_cutoff()] for an example.
#' @name cut_rules
NULL

# `find` gets the available scores, turned so that high is suspicious, the name of the score,
# and the cier_score object. It returns cut_at(). A new rule is a function like those below.
# `value` is only for print().
new_cier_cut <- function(name, index, find, value = NULL) {
  structure(list(name = name, index = index, find = find, value = value), class = "cier_cut")
}

# Inf: evaluated, but nobody is beyond the cut-off. NA: could not be evaluated.
cut_at <- function(cutoff, inclusive = FALSE, nominal = NA_real_, note = NA_character_) {
  list(cutoff = cutoff, inclusive = inclusive, nominal = nominal, note = note)
}

#' @rdname cut_rules
#' @export
cut_share <- function(share = NULL, index = "composites") {
  call <- rlang::current_env()
  if (!is.null(share) && !(is_number(share) && share > 0 && share < 1)) {
    cier_abort("cier_error_input", "{.arg share} must be a single number between 0 and 1.",
               data = list(arg = "share"), call = call)
  }
  check_cut_index(index, call = call)
  new_cier_cut("share", index, function(x, score, scores) {
    share <- share %||% if (score %in% names(composites)) .025 else .05
    # .07 * 100 is slightly more than 7
    n_flagged <- max(1, ceiling(round(share * length(x), 10L)))
    cutoff <- sort(x, decreasing = TRUE)[n_flagged]
    if (cutoff == min(x)) {
      return(cut_at(NA_real_, nominal = share, note = "everybody would be flagged"))
    }
    cut_at(cutoff, inclusive = TRUE, nominal = share)
  }, value = share)
}

#' @rdname cut_rules
#' @export
cut_elbow <- function(index = "composites") {
  check_cut_index(index, call = rlang::current_env())
  new_cier_cut("elbow", index, function(x, score, scores) cut_at_knee(x, elbow_position, 3L))
}

#' @rdname cut_rules
#' @export
cut_kneedle <- function(index = "composites") {
  check_cut_index(index, call = rlang::current_env())
  new_cier_cut("kneedle", index, function(x, score, scores) cut_at_knee(x, kneedle_position, 4L))
}

#' @rdname cut_rules
#' @export
cut_convention <- function(index = NULL) {
  if (!is.null(index)) {
    check_cut_index(index, c("each", names(conventions)), rlang::current_env())
  }
  new_cier_cut("convention", index, function(x, score, scores) {
    if (scores$by != "person") {
      return(cut_at(NA_real_, note = whole_only))
    }
    cut_at(conventions[[score]](sum(scores$n_items)), inclusive = score == "longstring")
  })
}

#' @rdname cut_rules
#' @export
cut_mean_sd <- function(k = .4) {
  if (!is_number(k)) {
    cier_abort("cier_error_input", "{.arg k} must be a single number.",
               data = list(arg = "k"), call = rlang::current_env())
  }
  new_cier_cut("mean_sd", "longstring", function(x, score, scores) {
    if (scores$by != "person") {
      return(cut_at(NA_real_, note = whole_only))
    }
    if (length(x) < 2L) {
      return(cut_at(NA_real_, note = "fewer than 2 scores"))
    }
    if (is_constant(x)) {
      return(cut_at(Inf, note = "nobody: all scores are equal"))
    }
    cut_at(round(mean(x) + k * stats::sd(x), 10L))
  }, value = k)
}

#' @rdname cut_rules
#' @export
cut_fixed <- function(...) {
  limits <- list(...)
  index <- rlang::names2(limits)
  combined <- index %in% c("composites", names(composites))
  if (length(limits) == 0L || !all(vapply(limits, is_number, NA)) ||
        any(combined | index %in% c("", "each")) || anyDuplicated(index) > 0L) {
    cier_abort("cier_error_input", c(
      "{.fn cut_fixed} needs one finite number per index, named by the index.",
      x = if (any(combined)) "Composites cannot have one: their values depend on the sample.",
      i = "For example {.code cut_fixed(longstring = 10, time = 1)}."
    ), data = list(arg = "..."), call = rlang::current_env())
  }
  limits <- vapply(limits, as.numeric, 1)
  new_cier_cut("fixed", index, function(x, score, scores) {
    if (scores$by != "person" && score == "longstring") {
      return(cut_at(NA_real_,
                    note = "here a share of the block, not a number of items; use cut_share()"))
    }
    sign <- if (scores$suspicious[[score]] == "high") 1 else -1
    # Rounded like the scores, which would otherwise miss a threshold such as 1 / 3.
    cut_at(sign * round(limits[[score]], 10L), inclusive = TRUE)
  }, value = paste(limits, collapse = ", "))
}

#' @rdname cut_rules
#' @export
cut_bootstrap <- function(null, alpha = .01, index = NULL) {
  call <- rlang::current_env()
  check_class(null, "cier_null", "cier_null", call)
  if (!(is_number(alpha) && alpha > 0 && alpha < 1)) {
    cier_abort("cier_error_input", "{.arg alpha} must be a single number between 0 and 1.",
               data = list(arg = "alpha"), call = call)
  }
  simulated <- unique(unlist(lapply(null$scores, function(s) dimnames(s)[[3L]])))
  if (!is.null(index) && !identical(index, "each") &&
        !(is.character(index) && length(index) > 0L && all(index %in% simulated))) {
    cier_abort("cier_error_input", "{.arg index} must be {.val each} or among the indices in \\
               {.arg null}: {.val {simulated}}.", data = list(arg = "index"), call = call)
  }
  rule <- new_cier_cut("bootstrap", unique(index), NULL, value = alpha)
  rule$null <- null
  rule
}

whole_only <- "defined for whole questionnaires only"

# Turned so that high is suspicious, as the scores that `find` gets.
conventions <- list(
  longstring = function(n_items) n_items / 2,
  rpr = function(n_items) -.3,
  person_total = function(n_items) 0,
  time = function(n_items) -2
)

# From the position of the knee to its share, and to the quantile that cuts off this share.
cut_at_knee <- function(x, position, min_scores) {
  if (length(x) < min_scores) {
    return(cut_at(NA_real_, note = paste("fewer than", min_scores, "scores")))
  }
  if (is_constant(x)) {
    return(cut_at(Inf, note = "nobody: all scores are equal"))
  }
  share <- position(x) / length(x)
  if (is.na(share)) {
    return(cut_at(Inf, note = "nobody: no clear bend"))
  }
  cut_at(stats::quantile(x, 1 - share, names = FALSE, type = 7L), nominal = share)
}

# Both count positions from the most suspicious score.
# Rounded, so that equal distances are not told apart by floating-point noise.
elbow_position <- function(x) {
  n <- length(x)
  height <- (sort(x, decreasing = TRUE) - min(x)) / (max(x) - min(x))
  line <- (n - seq_len(n)) / (n - 1)
  which.max(round(line - height, 10L))
}

# Sensitivity 1 as in the paper. It leaves the smoothing open; the value is fixed because one
# chosen from the data (GCV) can differ between computers. By default, smooth.spline() uses only
# some of 50 or more knots, and the knee would depend on which ones.
kneedle_position <- function(x) {
  n <- length(x)
  smooth <- stats::smooth.spline(seq_len(n), sort(x), spar = .1, all.knots = TRUE)$y
  drop <- rev(max(smooth) - smooth) / (max(smooth) - min(smooth))
  above <- drop - (seq_len(n) - 1) / (n - 1)
  peaks <- which(diff(sign(diff(above))) == -2) + 1L
  ends <- c(peaks[-1L] - 1L, n)
  for (i in seq_along(peaks)) {
    if (min(above[peaks[i]:ends[i]]) < above[peaks[i]] - 1 / (n - 1)) {
      return(peaks[i])
    }
  }
  NA_integer_
}

is_number <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)

is_constant <- function(x) all(x == x[1L])

# Without `allowed`, it can also be the user's own index, which only `scores` knows.
check_cut_index <- function(index, allowed = index, call) {
  if (!rlang::is_string(index) || !index %in% allowed) {
    cier_abort("cier_error_input", if (identical(allowed, index)) {
      "{.arg index} must be a single name."
    } else {
      "{.arg index} must be one of {.or {.val {allowed}}}."
    }, data = list(arg = "index"), call = call)
  }
}

#' @export
print.cier_cut <- function(x, ...) {
  cat("<cier_cut> ", x$name, if (!is.null(x$value)) paste0(" ", x$value),
      if (!is.null(x$index)) paste0(" on ", paste(x$index, collapse = ", ")), "\n", sep = "")
  invisible(x)
}
