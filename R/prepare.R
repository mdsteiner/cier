#' Prepare survey responses
#'
#' Checks the responses and what you know about the questionnaire, and shows which indices
#' can be computed with it. This is the first step of every analysis with cier.
#'
#' @param responses Matrix or data frame with one row per person and one column per item, `NA`
#'   for missing answers. Use the **raw answers as collected**: not reverse-scored, not
#'   averaged, not imputed. Leave out all other columns.
#' @param scales Vector with the scale of each item. For scales with subscales, give the
#'   subscales. By default, scales are read from the item names (`ext_1`, `ext_2`, `agr_1`,
#'   ...) and reported.
#' @param reverse Reverse-keyed items: their names, or one `TRUE`/`FALSE` per item. `FALSE` if
#'   there are none. cier cannot tell if this is right. If all are wrong, e.g. because answers were
#'   already reverse-scored, [cut_convention()] flags very many persons (77%, not 31%, in
#'   [bfi_careless]), but [cut_share()] no more than usual. A few wrong items hardly show.
#' @param range Lowest and highest possible answer, e.g. `c(1, 5)`, or a matrix with one row
#'   per item and two columns if items differ. Needed if there are reverse-keyed items. State it
#'   in any case: answers outside reveal columns that are not items and codes for missing answers.
#' @param order Order in which the items were shown:
#'   * `"columns"`: as in the columns of `responses`, for everybody.
#'   * The **position of each item**: a vector (same order for everybody) or a person x item
#'     matrix. Entry 3 for an item means that it was shown third. Gaps left by items that are
#'     not in `responses` are closed. A person with a missing position gets no
#'     order-dependent indices.
#'   * `"unknown"`: not recorded.
#' @param seconds Response times in seconds: a vector of total times, or a matrix with one row
#'   per person and one column per item or per page. As many columns as items are read as
#'   times per item.
#'
#' @details
#' Nothing is guessed silently. If something is not stated, the indices that need it are not
#' computed:
#'
#' | Index | Needs |
#' |---|---|
#' | `longstring`, `lazr` | `order` |
#' | `irv` | - |
#' | `rpr` | `reverse`; at least 3 `scales` with 2 or more items |
#' | `person_total` | `reverse` |
#' | `time` | `seconds` |
#'
#' Scores per scale also need `scales`, scores per third of the questionnaire also need
#' `order`, and times per scale or third need times per item.
#'
#' Vectors and matrices whose names match the item names are matched by name, all others by
#' position. A message tells you if there are names but none of them matches.
#'
#' @return An object of class `cier_data`. Print it to see which indices can be computed, why
#'   others cannot, and in which order the first person saw the items.
#' @export
#' @examples
#' bfi <- bfi_careless[, 1:44]
#' # v_BFI_OP9_R is not reverse-keyed, despite its name (see ?bfi_careless)
#' reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
#' cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
cier_prepare <- function(responses, scales = NULL, reverse = NULL, range = NULL,
                         order = NULL, seconds = NULL) {
  call <- rlang::current_env()
  responses <- check_responses(responses, call)
  items <- colnames(responses)
  detected <- is.null(scales)
  reverse <- check_reverse(reverse, items, call)
  x <- new_cier_data(
    responses = responses,
    scales = check_scales(scales, items, call),
    reverse = reverse,
    range = check_range(range, responses, reverse, call),
    order = check_order(order, nrow(responses), items, call),
    seconds = check_seconds(seconds, nrow(responses), items, call)
  )
  inform_prepared(x, detected)
  x
}

new_cier_data <- function(responses, scales, reverse, range, order, seconds) {
  structure(list(responses = responses, scales = scales, reverse = reverse, range = range,
                 order = order, seconds = seconds), class = "cier_data")
}

# One message for everything cier read from the item names or was not told.
inform_prepared <- function(x, detected) {
  items <- colnames(x$responses)
  found <- scale_sizes(x$scales)
  numbered <- ends_in_number(items)
  odd <- cli::cli_vec(items[any(numbered) & !numbered], list("vec-trunc" = 5))
  formats <- answer_formats(x$range)
  bullets <- c(
    if (detected && !is.null(x$scales)) {
      c(i = "Scales read from the item names: {found}. Set {.arg scales} if this is wrong.")
    },
    if (is.null(x$scales)) {
      c("!" = "No scales recognised in the item names: no {.val rpr}, no scores per scale, and \\
               {.fn cier_sensitivity} only with a function of your own. Set {.arg scales}, even \\
               if there is only one.")
    },
    if (is.null(x$scales) && length(odd) > 0L) {
      c("!" = "Scales cannot be read from {.val {odd}}: no number at the end. Leave out what is \\
               not an item.")
    },
    if (any(x$reverse)) {
      c(i = "{sum(x$reverse)} item{?s} will be reverse-scored. {.arg responses} must be the \\
             raw answers, not yet reverse-scored.")
    },
    if (is.null(x$reverse)) {
      c("!" = "{.arg reverse} not stated: no {.val rpr} and no {.val person_total}. Name the \\
               reverse-keyed items, or use {.code reverse = FALSE} if there are none.")
    },
    if (is.null(x$range)) {
      c("!" = "{.arg range} not stated, {describe_answers(x$responses)}. State it to find codes \\
               for missing answers and columns that are not items.")
    },
    if (length(formats) > 1L) {
      c("!" = "Items have different answer formats ({formats}), which distorts {.val irv}, \\
               {.val longstring}, {.val rpr} and {.val person_total}. Prepare and score the items \\
               of each format separately.")
    },
    if (x$order$status == "not stated") {
      c("!" = "{.arg order} not stated: no {.val longstring}, no {.val lazr} and no scores per \\
               third. Use {.code order = \"columns\"} if everybody saw the items in the order \\
               of the columns.")
    },
    if (!all(is.na(x$seconds$values))) {
      c(i = "Median time: {time_per_item(x)} s per item. Convert {.arg seconds} if this is wrong.")
    }
  )
  if (length(bullets) > 0L) {
    cier_inform("cier_message_prepare", bullets)
  }
}

scale_sizes <- function(scales) {
  sizes <- table(factor(scales, unique(scales)))
  paste0(names(sizes), " (", sizes, ")", collapse = ", ")
}

answer_formats <- function(range) {
  unique(paste(range[, 1L], "to", range[, 2L], recycle0 = TRUE))
}

describe_answers <- function(responses) {
  if (all(is.na(responses))) {
    return("no answers")
  }
  paste("answers from", paste(range(responses, na.rm = TRUE), collapse = " to "))
}

#' @export
print.cier_data <- function(x, ...) {
  items <- colnames(x$responses)
  n_missing <- sum(is.na(x$responses))
  cat(sprintf("<cier_data> %d persons, %d items, %d missing answers\n", nrow(x$responses),
              length(items), n_missing))
  field <- function(label, ...) {
    cat(strwrap(paste0(...), width = 88L, initial = formatC(label, width = -10L),
                prefix = strrep(" ", 10L)), sep = "\n")
  }
  field("Scales:", if (is.null(x$scales)) "not stated" else scale_sizes(x$scales))
  field("Reverse:", if (is.null(x$reverse)) "not stated" else paste(sum(x$reverse), "items"))
  field("Range:", paste(c(if (is.null(x$range)) "not stated", answer_formats(x$range),
                          describe_answers(x$responses)), collapse = ", "))
  field("Order:", describe_order(x$order, items))
  seconds <- if (!is.null(x$seconds)) {
    paste0("per ", c(total = "person", item = "item", page = "page")[[x$seconds$unit]],
           ", median ", time_per_item(x), " s per item")
  }
  field("Seconds:", seconds %||% "not stated")

  levels <- c("person", "scale", "third")
  reasons <- vapply(levels, function(by) index_reasons(x, by), character(nrow(index_table)))
  cat("\nIndices that can be computed\n")
  for (by in levels) {
    possible <- index_table$index[is.na(reasons[, by])]
    field(paste0("  ", by, ":"), if (length(possible)) paste(possible, collapse = ", ") else "none")
  }
  if (is.na(reasons["rpr", "third"])) {
    field("", "(rpr only in thirds with 2 items of each of 3 scales)")
  }
  missing <- stats::na.omit(reasons[, "person"])
  missing <- paste0("  ", names(missing), ": ", missing, recycle0 = TRUE)
  # Per scale and third, only what comes on top of the reasons per person.
  for (by in levels[-1L]) {
    extra <- is.na(reasons[, "person"]) & !is.na(reasons[, by])
    for (why in unique(reasons[extra, by])) {
      who <- paste(index_table$index[extra & reasons[, by] == why], collapse = ", ")
      missing <- c(missing, paste0("  ", who, " per ", by, ": ", why))
    }
  }
  if (length(missing) > 0L) {
    cat("\nNot computed", missing, sep = "\n")
  }
  invisible(x)
}

# Spells out a sequence, because positions given the wrong way round look valid otherwise.
describe_order <- function(order, items) {
  if (is.null(order$position)) {
    return(order$status)
  }
  position <- order$position
  text <- if (order$status == "columns") "as in the columns" else "same for all persons"
  person <- 1L
  if (is.matrix(position)) {
    complete <- which(!is.na(position[, 1L]))
    person <- complete[1L]
    text <- "per person"
    if (length(complete) < nrow(position)) {
      text <- paste0(text, " (missing for ", nrow(position) - length(complete), ")")
    }
    position <- position[person, ]
  }
  seen <- items[presented_items(position)]
  first <- paste(seen[seq_len(min(5L, length(seen)))], collapse = ", ")
  paste0(text, ". Person ", person, " saw ", first, if (length(seen) > 5L) ", ...")
}

# The median shows at a glance whether the times really are in seconds. Missing times are
# replaced by the person's mean, which is close enough for that.
time_per_item <- function(x) {
  total <- rowMeans(x$seconds$values, na.rm = TRUE) * ncol(x$seconds$values)
  format(stats::median(total, na.rm = TRUE) / ncol(x$responses), digits = 2L,
         scientific = FALSE)
}
