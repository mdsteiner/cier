#' Remove what was flagged
#'
#' `cier_act()` excludes the flagged persons, or sets the flagged scales or thirds to `NA`.
#' `cier_random()` removes as many persons or blocks at random, as a comparison: changes that also
#' occur then come from the smaller sample, not from the choice of persons.
#'
#' @param flags Object from [cier_flag()].
#' @param action `"exclude"` removes whole persons and needs flags per person. `"partial"` sets
#'   the answers in flagged blocks to `NA` and needs flags per scale or third.
#' @param rule Name of the rule to act on, or of a column with `TRUE` and `FALSE` that you added to
#'   `$flags`, e.g. from an attention check. Can be left out if [cier_flag()] got only one rule.
#' @param x Object from `cier_act()`.
#' @param seed Whole number that makes the draw reproducible. With the same seed and data, smaller
#'   removals are part of larger ones. By default, R's current random numbers are used.
#'
#' @details
#' Nothing is removed where the flag is `NA`; printing the object shows how often this was so.
#'
#' `cier_random()` neither draws nor counts persons or blocks without any answer, because removing
#' them changes nothing. If some of them were flagged, it removes fewer than `cier_act()`.
#'
#' @return An object of class `cier_action`, a list with
#'   * `data`: data frame with the remaining raw answers. The row names are the row numbers in the
#'     data given to [cier_prepare()].
#'   * `mask`: person x item matrix, `TRUE` for all items of a removed person or block.
#'   * `kept`: for each of these rows, whether it is still in `data` (always with `"partial"`).
#'     Use `kept` and `mask` only on data with the same rows in the same order: after [na.omit()] or
#'     sorting, on that version, not on the original file. R mostly gives no error if it is wrong.
#'   * `removed`: the same as the flags, but `FALSE` where they are `NA`.
#'   * `action`, `rule`, `by`, `not_evaluated` (number of flags that are `NA`), and `x`, the
#'     object from [cier_prepare()].
#' @seealso [cier_sensitivity()] shows what the action changes.
#' @export
#' @examples
#' bfi <- bfi_careless[, 1:44]
#' reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
#' x <- cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
#' f <- cier_flag(cier_find_cutoff(cier_score(x, seed = 1), cut_share()))
#' d <- cier_act(f)
#' d
#' # The same persons in the complete data set
#' cleaned <- bfi_careless[d$kept, ]
#' cier_random(d, seed = 1)
#' # Your own flags, here from an attention check
#' f$flags$bogus <- bfi_careless$v_Bogus_Item >= 3
#' cier_act(f, rule = "bogus")
#'
#' # Only the flagged scales of a person, also in the complete data set
#' f <- cier_flag(cier_find_cutoff(cier_score(x, by = "scale"), cut_share()))
#' (d <- cier_act(f, "partial"))
#' cleaned <- bfi_careless
#' cleaned[names(d$data)][d$mask] <- NA
cier_act <- function(flags, action = c("exclude", "partial"), rule = NULL) {
  call <- rlang::current_env()
  check_class(flags, "cier_flags", "cier_flag", call)
  action <- rlang::arg_match(action)
  rules <- colnames(flags$n_indices)
  if (is.null(rule) && length(rules) == 1L) {
    rule <- rules
  }
  # Columns of flags that the user added, e.g. from an attention check, serve as well.
  columns <- union(rules, names(Filter(is.logical, flags$flags)))
  if (!rlang::is_string(rule) || !rule %in% columns) {
    cier_abort("cier_error_input", c(
      "{.arg rule} must be one of {.or {.val {columns}}}.",
      i = "A column that you add to {.code $flags} must hold {.code TRUE} and {.code FALSE}."
    ), data = list(arg = "rule"), call = call)
  }
  if ((action == "exclude") != (flags$by == "person")) {
    cier_abort("cier_error_input", c(
      "{.code action = \"{action}\"} does not go with flags per {flags$by}.",
      i = if (action == "exclude") {
        "Use {.code action = \"partial\"}, or start with {.code cier_score(by = \"person\")}."
      } else {
        "Use {.code action = \"exclude\"}, or start with {.code cier_score(by = \"scale\")} or \\
         {.code \"third\"}."
      }
    ), data = list(arg = "action"), call = call)
  }
  # By person and block, because users may have sorted or filtered the flags.
  flag <- flags$flags[[rule]]
  labels <- item_blocks(flags$x, flags$by)$labels
  n <- nrow(flags$x$responses)
  block <- if (flags$by == "person") 1L else match(flags$flags[[flags$by]], labels)
  unit <- match(flags$flags[["person"]], seq_len(n)) + (block - 1L) * n
  flagged <- unit[flag %in% TRUE]
  # Otherwise, flagged persons or blocks that are not recognised would be kept without a word.
  if (length(unit) != length(flag) || anyNA(flagged) || !all(flag %in% c(TRUE, FALSE, NA))) {
    needed <- c("person", if (flags$by != "person") flags$by, rule)
    cier_abort("cier_error_input", c(
      "{.code $flags} in {.arg flags} was changed and no longer fits the data.",
      i = "Keep the columns {.field {needed}} as {.fn cier_flag} returns them. Rows can be sorted \\
           or left out."
    ), data = list(arg = "flags"), call = call)
  }
  new_cier_action(flags$x, flags$by, action, rule,
                  removed = seq_len(n * length(labels)) %in% flagged,
                  not_evaluated = sum(is.na(flag)))
}

#' @rdname cier_act
#' @export
cier_random <- function(x, seed = NULL) {
  call <- rlang::current_env()
  check_class(x, "cier_action", "cier_act", call)
  check_seed(seed, call)
  units <- answered_units(x$x, x$by)
  drawn <- with_local_seed(seed, function() removal_orders(units, 1L))
  removed <- seq_along(x$removed) %in% drawn[seq_len(sum(x$removed[units])), 1L]
  new_cier_action(x$x, x$by, x$action, paste("random, as many as", x$rule), removed)
}

# removed: one value per person x block, in the order of the scores.
new_cier_action <- function(x, by, action, rule, removed, not_evaluated = 0L) {
  mask <- array(unit_of_answer(x, by) %in% which(removed), dim(x$responses),
                dimnames(x$responses))
  kept <- if (action == "exclude") !removed else rep(TRUE, nrow(mask))
  data <- as.data.frame(replace(x$responses, mask, NA))[kept, , drop = FALSE]
  structure(list(data = data, mask = mask, kept = kept, removed = removed, action = action,
                 rule = rule, by = by, not_evaluated = not_evaluated, x = x),
            class = "cier_action")
}

# For each answer the row of the scores it belongs to. NA in thirds of persons without an order.
unit_of_answer <- function(x, by) {
  n <- nrow(x$responses)
  blocks <- item_blocks(x, by)
  block <- blocks$block[rep_len(seq_len(nrow(blocks$block)), n), , drop = FALSE]
  if (by == "third") {
    block[blocks$no_order, ] <- NA
  }
  row(block) + (block - 1L) * n
}

answered_units <- function(x, by) {
  sort(unique(unit_of_answer(x, by)[!is.na(x$responses)]))
}

# One random order of the units per draw. Every rule removes the first ones, as many as it
# flagged, so that rules are compared on the same draws.
removal_orders <- function(units, draws) {
  drawn <- replicate(draws, sample.int(length(units)), simplify = FALSE)
  matrix(units[unlist(drawn)], ncol = draws)
}

#' @export
print.cier_action <- function(x, ...) {
  units <- unit_text(x$by)
  cat("<cier_action> ", x$action, ", rule: ", x$rule, "\n", sep = "")
  cat("  ", sum(x$removed), " of ", length(x$removed), " ", units,
      if (x$action == "exclude") " excluded" else " set to NA", "\n", sep = "")
  if (x$not_evaluated > 0L) {
    cat("  ", x$not_evaluated, " ", units, " not evaluated and kept\n", sep = "")
  }
  if (x$action == "partial") {
    emptied <- rowSums(!is.na(x$data)) == 0L & rowSums(!is.na(x$x$responses)) > 0L
    cat("  ", sum(rowSums(x$mask) > 0L), " persons affected, ", sum(emptied),
        " of them without any answer left\n", sep = "")
  }
  cat("\nThe remaining answers are in $data; ", if (x$action == "exclude") {
    "$kept selects the same persons in your data.\n"
  } else {
    "$mask shows which ones were set to NA.\n"
  }, sep = "")
  invisible(x)
}
