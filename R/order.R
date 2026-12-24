# Presentation order has two directions, and mixing them up raises no error because both are
# permutations. `position[i, j]` is the position at which person i saw item j; this is what
# users supply and what `cier_data` stores. presented_items() gives the inverse, the item at
# each position. Its own inverse is the function itself.

# position: vector (one order for all) or person x item matrix. Same shape back, holding
# column numbers. Persons with a missing position get NA throughout.
presented_items <- function(position) {
  if (!is.matrix(position)) {
    return(order(position))
  }
  n <- nrow(position)
  cell <- order(row(position), position)
  items <- matrix((cell - 1L) %/% n + 1L, n, ncol(position), byrow = TRUE)
  items[rowSums(is.na(position)) > 0L, ] <- NA_integer_
  items
}

# list(status, position). `position` is NULL when the order is not known; otherwise it holds
# ranks 1..J, so gaps left by items that are not in `responses` are closed.
check_order <- function(order, n, items, call) {
  if (is.null(order)) {
    return(list(status = "not stated", position = NULL))
  }
  if (identical(order, "unknown")) {
    return(list(status = "unknown", position = NULL))
  }
  if (identical(order, "columns")) {
    return(list(status = "columns", position = seq_along(items)))
  }
  check_not_text(order, n, items, call)
  shared <- length(dim(order)) < 2L
  if (shared) {
    # By way of a data frame, so that a vector gets the same checks as a column.
    labels <- names(order)
    order <- t(as_number_matrix(list2DF(list(order = order)), "order", call))
    dimnames(order) <- list(NULL, labels)
  }
  position <- align_items(as_number_matrix(order, "order", call), items, "order", call)
  if (ncol(position) != length(items) || !(shared || nrow(position) == n)) {
    cier_abort("cier_error_input", c(
      "{.arg order} must give one position per item, or a person x item matrix.",
      x = "Expected {length(items)} item{?s} and {n} person{?s}, got \\
           {ncol(position)} x {nrow(position)}."
    ), data = list(arg = "order"), call = call)
  }
  check_positions(position, items, call)
  position <- presented_items(presented_items(position))
  list(status = "positions", position = if (shared) position[1L, ] else position)
}

# Text is usually item names in the sequence shown, or positions read as text.
check_not_text <- function(order, n, items, call) {
  is_text <- function(v) is.character(v) || is.factor(v)
  text <- if (is.data.frame(order)) names(which(vapply(order, is_text, NA)))
  if (is_text(order) || length(text) > 0L) {
    entries <- unlist(lapply(if (is.data.frame(order)) order[text] else list(order), as.character))
    entries <- entries[!is.na(entries)]
    numbers <- !any(entries %in% items) && !anyNA(suppressWarnings(as.numeric(entries)))
    suggested <- if (numbers) text_to_numbers(order) else names_to_positions(order, n, items)
    convert <- suggested$code
    cier_abort("cier_error_input", c(
      "{.arg order} must be {.val columns}, {.val unknown}, or the position of each item.",
      x = if (length(text) > 0L) "Text in column{?s} {.val {text}}.",
      i = if (numbers) {
        "Convert positions stored as text to numbers with {.code {convert}}."
      } else {
        "If {suggested$where} has the item names in the sequence shown, the positions are \
         {.code {convert}}."
      },
      i = if (!numbers && NCOL(order) > 1L && !isTRUE(suggested$per_item)) {
        "Leave out columns that are not about items, e.g. an ID, and convert positions stored as \
         text to numbers."
      }
    ), data = list(arg = "order", columns = text, convert = convert), call = call)
  }
}

text_to_numbers <- function(order) {
  list(code = if (is.data.frame(order)) {
    "order[] <- lapply(order, function(v) as.numeric(as.character(v)))"
  } else if (is.factor(order)) {
    "order <- as.numeric(as.character(order))"
  } else {
    "storage.mode(order) <- \"double\""
  })
}

names_to_positions <- function(order, n, items) {
  table <- length(dim(order)) == 2L && min(dim(order)) > 1L
  if (table && nrow(order) != n && nrow(order) == length(items)) {
    # One row per item, e.g. with the columns `position` and `item`.
    found <- vapply(seq_len(ncol(order)), function(j) sum(unlist(order[, j]) %in% items), 1L)
    column <- which.max(found)
    list(code = sprintf("match(colnames(responses), unlist(order[, %d]))", column),
         where = paste("column", column), per_item = TRUE)
  } else if (table) {
    list(code = "t(apply(order, 1, function(shown) match(colnames(responses), shown)))",
         where = "each row")
  } else {
    list(code = if (is.data.frame(order)) {
      "match(colnames(responses), unlist(order))"
    } else {
      "match(colnames(responses), order)"
    }, where = "it")
  }
}

check_positions <- function(position, items, call) {
  if (any(position != round(position), na.rm = TRUE)) {
    cier_abort("cier_error_input", "{.arg order} must contain whole numbers (positions).",
               data = list(arg = "order"), call = call)
  }
  complete <- rowSums(is.na(position)) == 0L
  if (!any(complete)) {
    without <- items[colSums(is.na(position)) > 0L]
    cier_abort("cier_error_input", c(
      "{.arg order} never has a position for every item.",
      x = "Missing for {.val {without}}.",
      i = "Use {.code order = \"unknown\"} if the order was not recorded."
    ), data = list(arg = "order"), call = call)
  }
  twice <- which(complete & apply(position, 1L, anyDuplicated) > 0L)
  if (length(twice) > 0L) {
    cier_abort("cier_error_input", c(
      "{.arg order} gives two items the same position.",
      x = "Affected row{?s}: {.val {as.character(twice)}}."
    ), data = list(arg = "order", rows = twice), call = call)
  }
}
