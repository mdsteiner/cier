# The indices whose simulated scores at the level of `scores` can give a cut-off.
simulated_indices <- function(rule, scores, call) {
  null <- rule$null
  simulated <- null$scores[[scores$by]]
  if (is.null(simulated)) {
    cier_abort("cier_error_input", c(
      "The null distribution has no scores per {scores$by}.",
      i = "Add {.val {scores$by}} to {.arg by} in {.fn cier_null}."
    ), data = list(arg = "rules"), call = call)
  }
  # With names, because scales of the same length can be in another order.
  same_blocks <- identical(null$n_items[[scores$by]], scores$n_items)
  index <- intersect(dimnames(simulated)[[3L]], colnames(scores$reasons))
  if (!is.null(rule$index) && !identical(rule$index, "each")) {
    index <- intersect(index, rule$index)
  }
  differs <- differing_items(null$items, describe_items(scores$x), scores$by, index)
  if (!same_blocks || length(differs) > 0L) {
    cier_abort("cier_error_input", c(
      "{.arg scores} and the null distribution must come from the same questionnaire.",
      x = if (length(differs) > 0L) {
        "In the null distribution, some items have another {.or {differs}}."
      }
    ), data = list(arg = "rules", differs = differs), call = call)
  }
  varies <- apply(simulated, 3L, function(v) {
    v <- round(v[!is.na(v)], 10L)
    length(v) > 0L && !is_constant(v)
  })
  if (!any(varies)) {
    cier_abort("cier_error_input", "The simulated scores per {scores$by} are all missing or all \\
               the same, so they give no cut-off.", data = list(arg = "rules"), call = call)
  }
  names(which(varies))
}

# What the indices need to know about each item; NULL if it was not stated. The position is left
# out if it differs between persons, because it then differs between samples as well.
describe_items <- function(x) {
  key <- if (!is.null(x$reverse)) keying(x)
  position <- x$order$position
  if (is.matrix(position)) {
    position <- unique(position[!is.na(position[, 1L]), , drop = FALSE])
    position <- if (nrow(position) == 1L) position[1L, ]
  }
  list(name = colnames(x$responses), scales = x$scales,
       keying = if (!is.null(key)) paste(key$sign, key$shift),
       position = unname(position))
}

# In what the items of the null differ from those scored, as far as `index` uses it. As in
# cier_prepare(), items are matched by name, or by position if no name matches.
differing_items <- function(simulated, scored, by, index) {
  item <- match(scored$name, simulated$name)
  if (all(is.na(item))) {
    item <- seq_along(scored$name)
  } else if (anyNA(item)) {
    return("name")
  }
  differ <- function(what, form = identity) {
    !is.null(simulated[[what]]) && !is.null(scored[[what]]) &&
      !identical(form(simulated[[what]][item]), form(scored[[what]]))
  }
  # rpr needs to know which items belong together, but not the names of the scales.
  grouping <- function(v) match(v, unique(v))
  raw <- index_table$index[!index_table$reverse]
  other_scales <- if (by == "scale") {
    differ("scales")
  } else {
    "rpr" %in% index && differ("scales", grouping)
  }
  # Per scale, only the sequence within the scale matters.
  within <- function(v) if (by == "scale") stats::ave(v, scored$scales, FUN = rank) else v
  uses_order <- by == "third" || any(index %in% index_table$index[index_table$order])
  c(if (other_scales) "scale", if (!all(index %in% raw) && differ("keying")) "keying",
    if (uses_order && differ("position", within)) "position")
}

# Persons: every index has its own cut-off. The level alpha is divided by the number of indices
# that were scored for a person, so there is one row for each such number.
bootstrap_persons <- function(rule, cuttable) {
  scored <- !is.na(cuttable$value[, rule$scores, drop = FALSE])
  n_scored <- rowSums(scored)
  rows <- lapply(rule$scores, function(index) {
    null <- cuttable$sign[[index]] * round(rule$null$scores$person[, 1L, index], 10L)
    counts <- sort(unique(n_scored[scored[, index]]), decreasing = TRUE)
    if (length(counts) == 0L) {
      return(cutoff_row(index, cuttable, cut_at(NA_real_, note = "nobody has a score")))
    }
    do.call(rbind, lapply(counts, function(m) {
      cutoff <- stats::quantile(null, 1 - rule$value / m, na.rm = TRUE, names = FALSE, type = 7L)
      cutoff_row(index, cuttable, cut_at(cutoff), alpha = rule$value / m, n_indices = m)
    }))
  })
  list(cutoffs = do.call(rbind, rows))
}

# Blocks: every index is standardised per block with the first half of the simulated persons. A
# person's largest z value over blocks and indices is compared with those of the second half. On
# short blocks many persons share this value, and a strict cut-off could flag nobody. Persons
# exactly at it are therefore flagged with the probability that makes the rate alpha.
# chance: a uniform random number per person.
bootstrap_blocks <- function(rule, name, cuttable, scores, chance) {
  null <- round(rule$null$scores[[scores$by]][, , rule$scores, drop = FALSE], 10L)
  observed <- array(round(as.matrix(scores$scores[rule$scores]), 10L),
                    c(length(chance), dim(null)[-1L]))
  first <- seq_len(nrow(null) %/% 2L)
  second <- null[-first, , , drop = FALSE]
  z <- matrix(NA_real_, nrow(observed), ncol(null))
  z_null <- matrix(NA_real_, nrow(second), ncol(null))
  used <- matrix(0, nrow(observed), ncol(null))
  for (index in rule$scores) {
    i <- match(index, rule$scores)
    for (b in seq_len(ncol(null))) {
      reference <- null[first, b, i]
      reference <- reference[!is.na(reference)]
      if (length(reference) == 0L || is_constant(reference)) next
      to_z <- function(x) {
        round(cuttable$sign[[index]] * (x - mean(reference)) / stats::sd(reference), 10L)
      }
      used[, b] <- used[, b] + !is.na(observed[, b, i])
      z[, b] <- pmax(z[, b], to_z(observed[, b, i]), na.rm = TRUE)
      z_null[, b] <- pmax(z_null[, b], to_z(second[, b, i]), na.rm = TRUE)
    }
  }
  largest <- do.call(pmax, c(asplit(z_null, 2L), na.rm = TRUE))
  cut <- cut_at_random(largest[!is.na(largest)], rule$value)
  if (all(is.na(z))) {
    cut <- list(cutoff = NA_real_, at_random = 0, note = "nobody has a score")
  } else if (any(z == cut$cutoff, na.rm = TRUE)) {
    cut$note <- sprintf("%s exactly at the cut-off flagged for a random %s of the persons",
                        paste0(scores$by, "s"), format_percent(cut$at_random))
  }
  score <- paste0("z_", name)
  as_column <- function(v) matrix(v, dimnames = list(NULL, score))
  cuttable$sign[score] <- 1
  cuttable$indices[score] <- paste(rule$scores, collapse = ", ")
  list(
    cutoffs = cutoff_row(score, cuttable, cut_at(cut$cutoff, note = cut$note),
                         alpha = rule$value),
    value = as_column(c(z)),
    n_indices = as_column(c(used)),
    flagged_at_cutoff = rep(chance < cut$at_random, ncol(null))
  )
}

# The smallest value that at most the share alpha of `x` exceeds, and the probability with which
# to flag those equal to it.
cut_at_random <- function(x, alpha) {
  if (length(x) == 0L) {
    return(list(cutoff = NA_real_, at_random = 0, note = "no simulated person has a score"))
  }
  # rounded, because .07 * 100 is slightly more than 7
  allowed <- round(alpha * length(x), 8L)
  cutoff <- sort(x, decreasing = TRUE)[min(floor(allowed) + 1, length(x))]
  list(cutoff = cutoff, at_random = (allowed - sum(x > cutoff)) / sum(x == cutoff),
       note = NA_character_)
}
