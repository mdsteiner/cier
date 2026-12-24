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
  if (is.character(order) || is.factor(order)) {
    cier_abort("cier_error_input", c(
      "{.arg order} must be {.val columns}, {.val unknown}, or the position of each item.",
      i = "If you have the item names in the sequence shown to one person, their positions \\
           are {.code match(colnames(responses), sequence)}."
    ), data = list(arg = "order"), call = call)
  }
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
