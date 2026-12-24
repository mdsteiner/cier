#' Flag persons, scales or thirds
#'
#' Applies the cut-offs. A flag says that a response pattern is unusual, not that somebody was
#' careless: look at the flagged cases before you act on them.
#'
#' @param cutoffs Object from [cier_find_cutoff()].
#'
#' @return An object of class `cier_flags`, a list with
#'   * `flags`: data frame with one row per person (and scale or third) and one column per rule.
#'     `NA` means that the rule could not evaluate this person, because no index was scored or no
#'     cut-off found. Do not read it as `FALSE`. The rows are those of `values` in `cutoffs`. For
#'     scales and thirds, their order can differ from that of sorted scores; combine the two with
#'     [merge()] by `person` and `scale` or `third`.
#'   * `n_indices`: matrix with the number of indices each flag rests on.
#'   * `rates`: data frame with the number of scores that were `evaluated` and `flagged`, the
#'     share the rule aimed at (`nominal`) and the share it flagged (`realised`, of those
#'     evaluated). For rules with several scores, the row `any` counts who is flagged by at
#'     least one. `alpha` is the share of careful persons that [cut_bootstrap()] accepts to flag;
#'     for scales and thirds, it refers to persons with any flagged block, not to blocks.
#'   * `by`, `x`: as in [cier_score()].
#' @seealso [cier_act()] to remove what was flagged.
#' @export
#' @inherit cier_find_cutoff examples
cier_flag <- function(cutoffs) {
  if (!inherits(cutoffs, "cier_cutoffs")) {
    cier_abort("cier_error_input", "{.arg cutoffs} must come from {.fn cier_find_cutoff}.",
               data = list(arg = "cutoffs"), call = rlang::current_env())
  }
  rules <- unique(cutoffs$cutoffs$rule)
  # Users may have sorted or filtered the values.
  cutoffs$values <- without_empty_rows(cutoffs$values)
  row <- match(unit_keys(cutoffs$values, cutoffs$by), rownames(cutoffs$n_indices))
  if (anyNA(row)) {
    columns <- c("person", if (cutoffs$by != "person") cutoffs$by)
    cier_abort("cier_error_input", c(
      "{sum(is.na(row))} row{?s} of {.code $values} in {.arg cutoffs} cannot be assigned.",
      i = "Keep the column{?s} {.field {columns}} as {?it is/they are}."
    ), data = list(arg = "cutoffs"), call = rlang::current_env())
  }
  flags <- cutoffs$values[c("person", if (cutoffs$by != "person") cutoffs$by)]
  n_indices <- matrix(0L, nrow(flags), length(rules), dimnames = list(NULL, rules))
  rates <- list()
  for (rule in rules) {
    rows <- cutoffs$cutoffs[cutoffs$cutoffs$rule == rule, ]
    scores <- unique(rows$score)
    several <- length(scores) > 1L
    counted <- cutoffs$n_indices[row, scores, drop = FALSE]
    alpha <- rows$alpha * ifelse(is.na(rows$n_indices), 1, rows$n_indices)
    alpha <- c(alpha[!is.na(alpha)], NA)[1L]
    beyond <- vapply(scores, function(score) {
      value <- cutoffs$values[[score]]
      own <- which(rows$score == score)
      if (length(own) > 1L) { # one cut-off for each number of scored indices
        own <- own[match(rowSums(counted), rows$n_indices[own])]
      }
      out <- match.fun(rows$compare[match(score, rows$score)])(value, rows$cutoff[own])
      at_cutoff <- cutoffs$flagged_at_cutoff[[rule]][row]
      if (is.null(at_cutoff)) out else out | (value == rows$cutoff[own] & at_cutoff)
    }, logical(nrow(flags)))
    beyond <- matrix(beyond, nrow(flags), length(scores))
    n_indices[, rule] <- as.integer(rowSums(replace(counted, is.na(beyond), 0L)))
    any_beyond <- rowSums(beyond, na.rm = TRUE) > 0L
    any_beyond[rowSums(!is.na(beyond)) == 0L] <- NA
    flags[[rule]] <- any_beyond
    if (several) {
      beyond <- cbind(beyond, any_beyond)
    }
    evaluated <- colSums(!is.na(beyond))
    flagged <- colSums(beyond, na.rm = TRUE)
    rates[[rule]] <- data.frame(
      rule = rule, score = c(scores, if (several) "any"), evaluated = evaluated,
      flagged = flagged, nominal = c(rows$nominal[match(scores, rows$score)], if (several) NA),
      alpha = c(rep(if (several) NA else alpha, length(scores)), if (several) alpha),
      realised = ifelse(evaluated > 0L, flagged / evaluated, NA), row.names = NULL
    )
  }
  rates <- do.call(rbind, unname(rates))
  structure(list(flags = flags, n_indices = n_indices, rates = rates, by = cutoffs$by,
                 x = cutoffs$x), class = "cier_flags")
}

#' @export
print.cier_flags <- function(x, ...) {
  units <- if (x$by == "person") "persons" else paste0("person x ", x$by, " blocks")
  cat("<cier_flags> ", nrow(x$flags), " ", units, "\n", sep = "")
  shown <- x$rates
  shown$nominal <- if (any(!is.na(shown$nominal))) format_percent(shown$nominal)
  shown$alpha <- if (any(!is.na(shown$alpha))) format_percent(shown$alpha, 2L)
  shown$realised <- format_percent(shown$realised)
  print(shown, row.names = FALSE)
  cat("\nFlags are in $flags; NA means not evaluated, not inconspicuous.\n")
  invisible(x)
}
