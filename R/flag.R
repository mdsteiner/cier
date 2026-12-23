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
#'     cut-off found. Do not read it as `FALSE`.
#'   * `n_indices`: matrix with the number of indices each flag rests on.
#'   * `rates`: data frame with the number of scores that were `evaluated` and `flagged`, the
#'     share the rule aimed at (`nominal`) and the share it flagged (`realised`, of those
#'     evaluated). For rules with several scores, the row `any` counts who is flagged by at
#'     least one.
#'   * `by`: as in [cier_score()].
#' @export
#' @inherit cier_find_cutoff examples
cier_flag <- function(cutoffs) {
  if (!inherits(cutoffs, "cier_cutoffs")) {
    cier_abort("cier_error_input", "{.arg cutoffs} must come from {.fn cier_find_cutoff}.",
               data = list(arg = "cutoffs"), call = rlang::current_env())
  }
  rules <- unique(cutoffs$cutoffs$rule)
  flags <- cutoffs$values[c("person", if (cutoffs$by != "person") cutoffs$by)]
  n_indices <- matrix(0L, nrow(flags), length(rules), dimnames = list(NULL, rules))
  rates <- list()
  for (rule in rules) {
    rows <- cutoffs$cutoffs[cutoffs$cutoffs$rule == rule, ]
    beyond <- vapply(seq_len(nrow(rows)), function(i) {
      match.fun(rows$compare[i])(cutoffs$values[[rows$score[i]]], rows$cutoff[i])
    }, logical(nrow(flags)))
    beyond <- matrix(beyond, nrow(flags))
    counted <- cutoffs$n_indices[, rows$score, drop = FALSE]
    n_indices[, rule] <- as.integer(rowSums(replace(counted, is.na(beyond), 0L)))
    any_beyond <- rowSums(beyond, na.rm = TRUE) > 0L
    any_beyond[rowSums(!is.na(beyond)) == 0L] <- NA
    flags[[rule]] <- any_beyond
    if (nrow(rows) > 1L) {
      beyond <- cbind(beyond, any_beyond)
    }
    evaluated <- colSums(!is.na(beyond))
    flagged <- colSums(beyond, na.rm = TRUE)
    rates[[rule]] <- data.frame(
      rule = rule, score = c(rows$score, if (nrow(rows) > 1L) "any"), evaluated = evaluated,
      flagged = flagged, nominal = c(rows$nominal, if (nrow(rows) > 1L) NA),
      realised = ifelse(evaluated > 0L, flagged / evaluated, NA), row.names = NULL
    )
  }
  rates <- do.call(rbind, unname(rates))
  structure(list(flags = flags, n_indices = n_indices, rates = rates, by = cutoffs$by),
            class = "cier_flags")
}

#' @export
print.cier_flags <- function(x, ...) {
  units <- if (x$by == "person") "persons" else paste0("person x ", x$by, " blocks")
  cat("<cier_flags> ", nrow(x$flags), " ", units, "\n", sep = "")
  shown <- x$rates
  shown$nominal <- format_percent(shown$nominal)
  shown$realised <- format_percent(shown$realised)
  print(shown, row.names = FALSE)
  cat("\nFlags are in $flags; NA means not evaluated, not inconspicuous.\n")
  invisible(x)
}
