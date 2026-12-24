# Input checks of cier_prepare(). Each returns its input in the form `cier_data` stores.

# Numeric matrix from a matrix or data frame. NA is the only missing value.
as_number_matrix <- function(x, arg, call) {
  if (!is.matrix(x) && !is.data.frame(x)) {
    cier_abort("cier_error_input", "{.arg {arg}} must be a matrix or data frame.",
               data = list(arg = arg), call = call)
  }
  usable <- function(v) NCOL(v) == 1L && (is.numeric(v) || all(is.na(v)))
  if (is.data.frame(x)) {
    bad <- names(x)[!vapply(x, usable, logical(1L))]
    if (length(bad) == 0L) {
      x <- matrix(as.numeric(unlist(lapply(x, without_codes))), nrow(x), ncol(x),
                  dimnames = list(NULL, names(x)))
    }
  } else {
    bad <- character(0L)
    if (!is.numeric(x) && !all(is.na(x))) {
      cier_abort("cier_error_input", "{.arg {arg}} must be numeric, not {.cls {typeof(x)}}.",
                 data = list(arg = arg), call = call)
    }
    storage.mode(x) <- "double"
  }
  if (length(bad) > 0L) {
    cier_abort("cier_error_input", c(
      "{.arg {arg}} must be numeric.",
      x = "Not a single column of numbers: {.val {bad}}.",
      i = "Leave out IDs and text, and convert answers stored as text or factor to numbers."
    ), data = list(arg = arg, columns = bad), call = call)
  }
  if (length(x) == 0L) {
    cier_abort("cier_error_input", "{.arg {arg}} has no rows or no columns.",
               data = list(arg = arg), call = call)
  }
  if (any(is.nan(x) | is.infinite(x))) {
    cier_abort("cier_error_input",
               "{.arg {arg}} contains NaN or infinite values; use {.code NA} for missing.",
               data = list(arg = arg), call = call)
  }
  x
}

# Numbers of a column, with the missing codes declared in SPSS data (read with haven) as NA.
# Read from the attributes, because is.na() knows the codes only while haven is loaded.
without_codes <- function(v) {
  out <- as.numeric(v)
  code <- out %in% attr(v, "na_values")
  span <- attr(v, "na_range")
  if (length(span) == 2L) {
    code <- code | (!is.na(out) & out >= span[1L] & out <= span[2L])
  }
  replace(out, code, NA)
}

# Names decide where they match the item names; without any match, position decides.
# A partial match is an error, since either reading could be wrong.
align_items <- function(x, items, arg, call) {
  given <- if (is.matrix(x)) colnames(x) else names(x)
  if (!any(given %in% items)) {
    if (!is.null(given)) {
      cier_inform("cier_message_prepare", c(
        "!" = "The names of {.arg {arg}} match no item of {.arg responses}, so its values are \\
               taken in the order of the columns."
      ), data = list(arg = arg))
    }
    return(x)
  }
  if (length(given) != length(items) || !setequal(given, items)) {
    odd <- c(setdiff(given, items), setdiff(items, given))
    cier_abort("cier_error_input", c(
      "The names of {.arg {arg}} match only some items of {.arg responses}.",
      x = "Not in both: {.val {odd}}."
    ), data = list(arg = arg, items = odd), call = call)
  }
  if (is.matrix(x)) x[, items, drop = FALSE] else x[items]
}

check_responses <- function(responses, call) {
  x <- as_number_matrix(responses, "responses", call)
  if (any(x != round(x) | abs(x) > .Machine$integer.max, na.rm = TRUE)) {
    cier_abort("cier_error_input", c(
      "{.arg responses} must be whole numbers.",
      i = "Use the answers as collected, not means or imputed values."
    ), data = list(arg = "responses"), call = call)
  }
  storage.mode(x) <- "integer"
  items <- colnames(x)
  if (is.null(items)) {
    items <- paste0("item", seq_len(ncol(x)))
  }
  if (anyNA(items) || !all(nzchar(items)) || anyDuplicated(items) > 0L) {
    cier_abort("cier_error_input", "The columns of {.arg responses} need unique names.",
               data = list(arg = "responses"), call = call)
  }
  dimnames(x) <- list(NULL, items)
  x
}

check_scales <- function(scales, items, call) {
  if (is.null(scales)) {
    return(detect_scales(items))
  }
  if (!is.atomic(scales) || length(scales) != length(items)) {
    cier_abort("cier_error_input", c(
      "{.arg scales} must be a vector with one scale label per item.",
      x = "Expected {length(items)} label{?s}, got {length(scales)}."
    ), data = list(arg = "scales"), call = call)
  }
  scales <- align_items(scales, items, "scales", call)
  scales <- as.character(scales)
  if (anyNA(scales) || !all(nzchar(scales))) {
    cier_abort("cier_error_input", "{.arg scales} must have a label for every item.",
               data = list(arg = "scales"), call = call)
  }
  scales
}

# The part of the name before the last number, e.g. "ext" for ext_1 and ext_2_R. NULL unless
# this gives at least two scales with two or more items: names such as item1 or ext1_t2 say
# nothing about scales.
detect_scales <- function(items) {
  if (!all(validEnc(items) & ends_in_number(items))) {
    return(NULL)
  }
  scales <- sub(numbered_name, "\\1", items, ignore.case = TRUE, perl = TRUE)
  if (!all(nzchar(scales)) || sum(table(scales) >= 2L) < 2L) {
    return(NULL)
  }
  scales
}

numbered_name <- "^(.*?)[._ -]*[0-9]+([._]?(r|rev))?$"

# By bytes, because names can be in another encoding than declared, e.g. umlauts from a file.
ends_in_number <- function(items) {
  grepl(numbered_name, items, ignore.case = TRUE, perl = TRUE, useBytes = TRUE)
}

check_reverse <- function(reverse, items, call) {
  if (is.null(reverse)) {
    return(NULL)
  }
  if (identical(reverse, FALSE)) {
    return(rep(FALSE, length(items)))
  }
  if (is.character(reverse)) {
    if (length(reverse) == 0L) { # e.g. from grep() with a pattern that matches nothing
      cier_abort("cier_error_input", "{.arg reverse} names no items. Use \\
                 {.code reverse = FALSE} if there are none.", data = list(arg = "reverse"),
                 call = call)
    }
    unknown <- setdiff(reverse, items)
    if (length(unknown) > 0L) {
      cier_abort("cier_error_input", c(
        "{.arg reverse} names items that are not in {.arg responses}.",
        x = "Unknown: {.val {unknown}}."
      ), data = list(arg = "reverse", items = unknown), call = call)
    }
    return(items %in% reverse)
  }
  if (!is.logical(reverse) || anyNA(reverse) || length(reverse) != length(items)) {
    cier_abort("cier_error_input", c(
      "{.arg reverse} must be {.code FALSE}, the names of the reverse-keyed items, or one \\
       {.code TRUE}/{.code FALSE} per item.",
      i = "Leave it out if the keying is not known."
    ), data = list(arg = "reverse"), call = call)
  }
  unname(align_items(reverse, items, "reverse", call))
}

check_seed <- function(seed, call) {
  if (!is.null(seed) && !rlang::is_integerish(seed, n = 1L, finite = TRUE)) {
    cier_abort("cier_error_input", "{.arg seed} must be a single whole number.",
               data = list(arg = "seed"), call = call)
  }
}

# Item x (min, max) matrix.
as_range_matrix <- function(range, items, call) {
  if (length(dim(range)) < 2L && length(range) == 2L) {
    range <- matrix(range, length(items), 2L, byrow = TRUE)
  } else if (length(dim(range)) == 2L && ncol(range) == 2L) {
    # A data frame without row names numbers its rows; these numbers are not item names.
    numbered <- is.data.frame(range) && .row_names_info(range) < 0L
    labels <- if (!numbered) rownames(range)
    range <- as_number_matrix(range, "range", call)
    range <- t(align_items(`colnames<-`(t(range), labels), items, "range", call))
  }
  if (!is.numeric(range) || !identical(dim(range), c(length(items), 2L)) ||
        !all(is.finite(range) & range == round(range)) || any(range[, 1L] >= range[, 2L])) {
    cier_abort("cier_error_input", c(
      "{.arg range} must be the lowest and highest possible answer, e.g. {.code c(1, 5)}.",
      i = "If items differ, use a matrix with one row per item and two columns."
    ), data = list(arg = "range"), call = call)
  }
  dimnames(range) <- list(items, c("min", "max"))
  range
}

check_range <- function(range, responses, reverse, call) {
  items <- colnames(responses)
  if (is.null(range)) {
    if (any(reverse)) {
      cier_abort("cier_error_input", c(
        "{.arg range} is needed to reverse-score items.",
        i = "Give the lowest and highest possible answer, e.g. {.code range = c(1, 5)}."
      ), data = list(arg = "range"), call = call)
    }
    return(NULL)
  }
  range <- as_range_matrix(range, items, call)
  outside <- t(responses) < range[, 1L] | t(responses) > range[, 2L]
  bad <- items[rowSums(outside, na.rm = TRUE) > 0L]
  if (length(bad) > 0L) {
    given <- range(responses[, bad], na.rm = TRUE)
    cier_abort("cier_error_input", c(
      "{.arg responses} has answers outside {.arg range}.",
      x = "Affected column{?s}: {.val {bad}}.",
      x = "The answers there go from {given[1]} to {given[2]}.",
      i = "Check {.arg range} first: it is the lowest and highest possible answer.",
      i = "Leave out columns that are not items, e.g. an ID.",
      i = "Recode codes for missing answers (e.g. -99) to {.code NA}."
    ), data = list(arg = "range", items = bad, answers = given), call = call)
  }
  range
}

# A vector becomes a data frame, so that its column gets the same checks. A time difference
# (end - start) comes in a unit that R chooses.
convert_seconds <- function(seconds, call) {
  if (inherits(seconds, "difftime") && length(dim(seconds)) == 2L) {
    convert <- c("units(seconds) <- \"secs\"", "seconds <- unclass(seconds)")
    cier_abort("cier_error_input", c(
      "{.arg seconds} is a matrix of time differences, not of numbers.",
      i = "Convert it with {.code {convert[1]}} and then {.code {convert[2]}}."
    ), data = list(arg = "seconds", convert = convert), call = call)
  }
  in_seconds <- function(v) if (inherits(v, "difftime")) as.numeric(v, units = "secs") else v
  if (is.data.frame(seconds)) {
    seconds[] <- lapply(seconds, in_seconds)
  } else if (length(dim(seconds)) < 2L) {
    seconds <- list2DF(list(seconds = in_seconds(seconds)))
  }
  seconds
}

# list(values, unit): person x 1 (total), x item, or x page.
check_seconds <- function(seconds, n, items, call) {
  if (is.null(seconds)) {
    return(NULL)
  }
  values <- as_number_matrix(convert_seconds(seconds, call), "seconds", call)
  if (nrow(values) != n || ncol(values) > length(items)) {
    cier_abort("cier_error_input", c(
      "{.arg seconds} must have one row per person and one column per item or page (or be a \\
       vector of total times).",
      x = "Got {nrow(values)} row{?s} and {ncol(values)} column{?s} for {n} person{?s} and \\
           {length(items)} item{?s}."
    ), data = list(arg = "seconds"), call = call)
  }
  unit <- if (ncol(values) == 1L) "total" else if (ncol(values) == length(items)) "item" else "page"
  if (any(values < 0, na.rm = TRUE) || unit == "total" && any(values == 0, na.rm = TRUE)) {
    cier_abort("cier_error_input", c(
      "{.arg seconds} has {if (unit == 'total') 'zero or '}negative times.",
      i = "Set invalid times to {.code NA}."
    ), data = list(arg = "seconds"), call = call)
  }
  # Names of pages are not expected to match; those of some items are an error.
  if (unit == "item" || unit == "page" && any(colnames(values) %in% items)) {
    values <- align_items(values, items, "seconds", call)
  }
  list(values = unname(values), unit = unit)
}
