#' Use an index of your own
#'
#' Describes an index that cier does not have, so that [cier_score()] and [cier_null()] compute
#' it along with the others.
#'
#' @param fun Function that gets the answers as a person x item matrix, with items in the order
#'   of the columns, and returns one number per person, `NA` if there is none. For scores per
#'   scale or third, it is called for each with the items in it, which can be a single one.
#'   Persons without any answer to these items always get `NA`.
#' @param suspicious Which scores are suspicious, `"high"` or `"low"`.
#' @param keyed Whether `fun` gets reverse-scored answers (`TRUE`) or raw ones.
#'
#' @details
#' The index is cut on its own or in [cut_bootstrap()], but is not part of the two composites.
#' Scores per third need the same order of the items for everybody.
#'
#' @return An object of class `cier_index`, to be passed in a named list as `index`.
#' @export
#' @examples
#' bfi <- bfi_careless[, 1:44]
#' reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
#' x <- cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
#' # Number of different answers
#' distinct <- cier_index(function(answers) {
#'   apply(answers, 1, function(a) length(unique(a[!is.na(a)])))
#' }, suspicious = "low", keyed = FALSE)
#' cier_score(x, index = list("irv", distinct = distinct))
cier_index <- function(fun, suspicious = c("high", "low"), keyed = TRUE) {
  call <- rlang::current_env()
  if (missing(suspicious)) {
    cier_abort("cier_error_input", "{.arg suspicious} must be {.val high} or {.val low}.",
               data = list(arg = "suspicious"), call = call)
  }
  suspicious <- rlang::arg_match(suspicious)
  if (!is.function(fun) || !rlang::is_bool(keyed)) {
    cier_abort("cier_error_input", "{.arg fun} must be a function, and {.arg keyed} {.code TRUE} \\
               or {.code FALSE}.", data = list(arg = "fun"), call = call)
  }
  structure(list(fun = fun, suspicious = suspicious, keyed = keyed), class = "cier_index")
}

# The names of the indices asked for (NULL: all), and the user's own indices by name.
split_index <- function(index, call) {
  if (!is.list(index)) {
    return(list(asked = index, own = list()))
  }
  if (inherits(index, "cier_index")) {
    index <- list(index)
  }
  is_own <- vapply(index, inherits, logical(1L), "cier_index")
  given <- rlang::names2(index)
  taken <- c(index_table$index, names(composites), "composites", "each", "person", "scale", "third")
  # z_ marks the scores of cut_bootstrap() for scales and thirds
  if (!all(is_own | vapply(index, rlang::is_string, NA)) || any(given[is_own] %in% c("", taken)) ||
        any(startsWith(given[is_own], "z_")) || anyDuplicated(given[is_own]) > 0L) {
    cier_abort("cier_error_input", c(
      "{.arg index} must be a list of names of indices and of {.fn cier_index} objects.",
      i = "Give your own ones a new name that does not start with {.val z_}, e.g. \\
           {.code list(\"irv\", mine = cier_index(...))}."
    ), data = list(arg = "index"), call = call)
  }
  asked <- given
  asked[!is_own] <- unlist(index[!is_own])
  list(asked = asked, own = index[is_own])
}

score_own <- function(own, x, blocks) {
  answers <- x$responses
  if (own$keyed) {
    key <- keying(x)
    answers <- sweep(sweep(answers, 2L, key$sign, `*`), 2L, key$shift, `+`)
  }
  value <- vapply(seq_along(blocks$labels), function(b) {
    in_block <- answers[, blocks$block[1L, ] == b, drop = FALSE]
    out <- own$fun(in_block)
    if (!(is.numeric(out) || all(is.na(out))) || length(out) != nrow(answers)) {
      cier_abort("cier_error_input", c(
        "The function in {.fn cier_index} must return one number per person.",
        x = "Expected {nrow(answers)}, got {length(out)} value{?s} of type {.cls {typeof(out)}}."
      ), data = list(arg = "index"), call = NULL)
    }
    # Counts, for example, would be 0 without any answer, which looks like a score.
    replace(as.numeric(out), rowSums(!is.na(in_block)) == 0L, NA)
  }, numeric(nrow(answers)))
  value[!is.finite(value)] <- NA
  list(value = c(value), status = as.integer(is.na(value)))
}
