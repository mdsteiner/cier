#' Compute indices of careless responding
#'
#' Computes the indices for every person, for every scale of every person, or for every third
#' of the questionnaire. The scores say how unusual a response pattern is, not that somebody
#' was careless.
#'
#' @param x Object from [cier_prepare()].
#' @param index Names of the indices (see Details), or a list of names and of your own indices
#'   from [cier_index()]. By default, all that can be computed.
#' @param by What gets a score: each `"person"`, each `"scale"` of a person, or each `"third"`
#'   of the items in the order in which the person saw them.
#' @param seed Whole number that makes `rpr` reproducible; the other indices involve no chance.
#'   By default, R's current random numbers are used.
#'
#' @details
#' High scores are suspicious for
#' * `longstring`: longest run of identical answers \bibcitep{johnson2005}.
#' * `lazr`: Laz.R, how well an answer predicts the next one; at most 1 \bibcitep{biemann2025}.
#'
#' Low scores are suspicious for
#' * `irv`: intra-individual response variability, the SD of a person's answers
#'   \bibcitep{dunn2018}.
#' * `rpr`: resampled personal reliability, the agreement between two random halves of each
#'   scale, averaged over 25 splits \bibcitep{goldammer2024}.
#' * `person_total`: correlation of a person's answers with the item means of all others
#'   \bibcitep{curran2016}.
#' * `time`: mean seconds per item over the whole questionnaire (or scale or third).
#'   \bibcitet{huang2012} used the two fastest pages instead. A total time is divided by all
#'   items, so persons who stop early look fast.
#'
#' `rpr` and `person_total` use reverse-scored answers, all others the raw answers. Per scale,
#' `longstring` and `lazr` look at the items of the scale in the order shown and ignore the
#' items of other scales in between. A missing answer interrupts a run; otherwise, scores rest
#' on the answers that are there.
#'
#' Be careful with `lazr` for few items: it is 1 whenever no answer is followed by two
#' different ones, so on a scale of 4 items the varied answers 2, 5, 1, 4 score as high as
#' 3, 3, 3, 3. \bibcitet{biemann2025} suggest 20 or more items. For `irv`, \bibcitet{dunn2018}
#' recommend 25 to 150 items: with fewer, persons hardly differ, and more can hide a careless part.
#'
#' Prepare, score and flag items with different answer formats separately, e.g. 0 to 3 and 1 to 7,
#' and join the flags with `|`. Mixed, always choosing the highest answer can look ordinary in `irv`
#' and `longstring`, `person_total` is high even for random answers, and `rpr` far too high or low.
#'
#' A score is `NA` if there is too little to compute it from, or if a page time is missing. `rpr`
#' and `person_total` are also `NA` for somebody whose reverse-scored answers are all the same:
#' who always chose the same answer without any reverse-keyed items, or always the midpoint.
#'
#' @return An object of class `cier_score`, a list with
#'   * `scores`: data frame with one row per person (and scale or third) and one column per
#'     index. `person` is the row in the data.
#'   * `reasons`: character matrix with the same rows and one column per index that says why a
#'     score is `NA`.
#'   * `by`: as above.
#'   * `n_items`: number of items per block, named by block (all items for `by = "person"`).
#'   * `suspicious`: for each index, whether `"high"` or `"low"` scores are suspicious.
#'   * `x`: the object from [cier_prepare()].
#' @references \bibshow{*}
#' @export
#' @examples
#' bfi <- bfi_careless[, 1:44]
#' reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
#' x <- cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
#' s <- cier_score(x, seed = 1)
#' s
#' head(s$scores)
#' cier_score(x, index = c("longstring", "irv"), by = "scale")
cier_score <- function(x, index = NULL, by = c("person", "scale", "third"), seed = NULL) {
  call <- rlang::current_env()
  check_class(x, "cier_data", "cier_prepare", call)
  by <- rlang::arg_match(by)
  check_seed(seed, call)
  index <- split_index(index, call)
  not_possible <- index_reasons(x, by, index$own)
  asked <- check_index(index$asked, not_possible, by, call)
  if (is.null(seed) && "rpr" %in% asked && is.na(not_possible[["rpr"]])) {
    cier_inform("cier_message_score", c(
      "!" = "{.val rpr} uses random splits. Set {.arg seed}, e.g. {.code seed = 1}; without it or \\
             {.fn set.seed}, scores and flags can change with every run."
    ))
  }
  compute_scores(x, asked, by, seed, index$own, not_possible)
}

compute_scores <- function(x, index, by, seed, own, not_possible) {
  blocks <- item_blocks(x, by)
  units <- data.frame(person = rep(seq_len(nrow(x$responses)), length(blocks$labels)))
  if (by != "person") {
    units[[by]] <- rep(blocks$labels, each = nrow(x$responses))
  }
  computed <- index[is.na(not_possible[index])]
  results <- compute_indices(x, blocks, computed, by, seed, own)
  scores <- reasons <- list()
  for (name in index) {
    reasons[[name]] <- rep_len(not_possible[[name]], nrow(units))
    scores[[name]] <- rep_len(NA_real_, nrow(units))
    if (name %in% computed) {
      scores[[name]] <- results[[name]]$value
      too_few <- if (name %in% names(own)) {
        "no answers, or its function gave no value"
      } else {
        index_table$too_few[index_table$index == name]
      }
      reasons[[name]] <- c(NA, too_few, "zero variance",
                           "presented position of an item missing")[results[[name]]$status + 1L]
    }
  }
  new_cier_score(cbind(units, scores), do.call(cbind, reasons), by,
                 n_items = block_sizes(by, x), suspicious = suspicious_ends(own)[index], x = x)
}

# For each index the values and status codes, persons x blocks. This is all the null needs.
compute_indices <- function(x, blocks, index, by, seed, own) {
  results <- c(
    if (any(c("longstring", "irv", "lazr", "person_total") %in% index)) {
      score_patterns(x, blocks)
    },
    if ("rpr" %in% index) list(rpr = score_rpr(x, blocks, seed)),
    if ("time" %in% index) list(time = score_time(x$seconds, blocks)),
    lapply(own[intersect(names(own), index)], score_own, x = x, blocks = blocks)
  )[index]
  if (length(blocks$no_order) > 0L) {
    without <- rep(seq_len(nrow(x$responses)) %in% blocks$no_order, length(blocks$labels))
    needs_order <- index_table$index[index_table$order]
    for (name in if (by == "third") index else intersect(index, needs_order)) {
      results[[name]]$value[without] <- NA
      results[[name]]$status[without] <- 3L
    }
  }
  results
}

new_cier_score <- function(scores, reasons, by, n_items,
                           suspicious = suspicious_ends()[colnames(reasons)], x = NULL) {
  structure(list(scores = scores, reasons = reasons, by = by, n_items = n_items,
                 suspicious = suspicious, x = x), class = "cier_score")
}

check_index_names <- function(asked, available, call) {
  if (!is.null(asked) &&
        (!is.character(asked) || length(asked) == 0L || !all(asked %in% available))) {
    cier_abort("cier_error_input", c(
      "{.arg index} must name indices of cier.",
      i = "Available: {.val {available}}."
    ), data = list(arg = "index"), call = call)
  }
}

# The indices to return. One that was asked for and cannot be computed stays, as NA.
check_index <- function(index, not_possible, by, call) {
  check_index_names(index, names(not_possible), call)
  asked <- unique(index) %||% names(not_possible)
  index <- unique(index) %||% names(which(is.na(not_possible)))
  without <- not_possible[asked][!is.na(not_possible[asked])]
  why <- paste0(names(without), ": ", without, recycle0 = TRUE)
  if (length(without) == length(asked)) {
    cier_abort("cier_error_no_index", c("No index can be computed per {by}.", why_bullets(why)),
               data = list(reasons = without), call = call)
  }
  if (any(index %in% names(without))) {
    cier_inform("cier_message_score", c("Not computed per {by} (scores are {.code NA}):",
                                        why_bullets(why)), data = list(reasons = without))
  }
  index
}

# item_at: the item at each position; block: the block of each item. Both have one row per
# person or a single one for everybody. Persons without an order (`no_order`) get that of the
# columns, which does not matter for indices that need no order; the others are removed later.
item_blocks <- function(x, by) {
  n_items <- ncol(x$responses)
  position <- x$order$position
  no_order <- integer(0L)
  if (is.null(position)) {
    position <- seq_len(n_items)
  } else if (is.matrix(position)) {
    no_order <- which(is.na(position[, 1L]))
    position[no_order, ] <- rep(seq_len(n_items), each = length(no_order))
  }
  as_rows <- function(v) if (is.matrix(v)) v else t(v)
  labels <- switch(by, person = 1L, scale = unique(x$scales), third = 1:3)
  block <- switch(by,
    person = rep(1L, n_items),
    scale = match(x$scales, labels),
    third = structure(thirds(n_items)[position], dim = dim(position))
  )
  list(item_at = as_rows(presented_items(position)), block = as_rows(block), labels = labels,
       no_order = no_order)
}

# Reverse-scored answer = shift + sign * answer. Without a stated keying, the indices that use
# it are not returned.
keying <- function(x) {
  if (!any(x$reverse)) {
    return(list(shift = numeric(ncol(x$responses)), sign = rep(1, ncol(x$responses))))
  }
  list(shift = ifelse(x$reverse, rowSums(x$range), 0), sign = ifelse(x$reverse, -1, 1))
}

keyed_answers <- function(x) {
  key <- keying(x)
  sweep(sweep(x$responses, 2L, key$sign, `*`), 2L, key$shift, `+`)
}

score_patterns <- function(x, blocks) {
  key <- keying(x)
  out <- patterns_cpp(x$responses, key$shift, key$sign, blocks$item_at, blocks$block,
                      length(blocks$labels))
  names <- c("longstring", "irv", "lazr", "person_total")
  lapply(stats::setNames(seq_along(names), names), function(k) {
    list(value = out$value[, k], status = out$status[, k])
  })
}

# 25 splits as in the simulation of Goldammer et al. (2024).
score_rpr <- function(x, blocks, seed) {
  key <- keying(x)
  priority <- with_local_seed(seed, function() replicate(25L, sample.int(ncol(x$responses))))
  scales <- unique(x$scales)
  out <- rpr_cpp(x$responses, key$shift, key$sign, match(x$scales, scales), length(scales),
                 blocks$block, length(blocks$labels), priority)
  list(value = out$value[, 1L], status = out$status[, 1L])
}

# Per item, the mean of the times that are there. A page can hold any number of items, so a
# missing page time leaves the mean per item unknown.
score_time <- function(seconds, blocks) {
  if (seconds$unit != "item") {
    value <- rowSums(seconds$values) / ncol(blocks$block)
  } else {
    in_row <- if (nrow(blocks$block) == 1L) 1L else row(seconds$values)
    block <- blocks$block[cbind(c(in_row), c(col(seconds$values)))]
    value <- vapply(seq_along(blocks$labels), function(b) {
      rowMeans(replace(seconds$values, block != b, NA), na.rm = TRUE)
    }, numeric(nrow(seconds$values)))
  }
  value[is.nan(value)] <- NA
  list(value = c(value), status = as.integer(is.na(value)))
}

#' @export
print.cier_score <- function(x, ...) {
  index <- colnames(x$reasons)
  values <- x$scores[index]
  blocks <- if (x$by != "person") sprintf(" x %d %ss", length(unique(x$scores[[x$by]])), x$by)
  cat("<cier_score> ", max(x$scores$person), " persons", blocks, "\n", sep = "")
  number <- function(f) {
    vapply(values, function(v) {
      v <- v[!is.na(v)]
      if (length(v) == 0L) "" else format(round(f(v), 2L), nsmall = 2L)
    }, character(1L))
  }
  print(data.frame(
    suspicious = unname(x$suspicious[index]),
    scored = colSums(!is.na(values)), min = number(min), median = number(stats::median),
    max = number(max), row.names = index
  ))
  not_scored <- unlist(lapply(index, function(name) {
    why <- table(x$reasons[, name])
    if (length(why) > 0L) {
      paste0("  ", name, ": ", paste0(names(why), " (", why, ")", collapse = ", "))
    }
  }))
  if (length(not_scored) > 0L) {
    cat("\nNot scored", not_scored, sep = "\n")
  }
  cat("\nScores are in $scores, reasons for missing scores in $reasons.\n")
  invisible(x)
}
