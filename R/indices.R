# What each index needs, its suspicious tail, and why a person can lack a score although the
# index can be computed. A new index is a kernel plus a row here.
index_table <- data.frame(
  index = c("longstring", "irv", "lazr", "rpr", "person_total", "time"),
  order = c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE),
  reverse = c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE),
  scales = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
  seconds = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
  suspicious = c("high", "low", "high", "low", "low", "low"),
  too_few = c("fewer than 2 answers", "fewer than 2 answers",
              "fewer than 2 pairs of adjacent answers",
              "fewer than 3 scales with answers in both halves",
              "fewer than 3 items answered by this person and by others",
              "response time missing")
)

# Why each index cannot be computed at level `by`, from what was stated in cier_prepare().
# NA means it can. Reasons that lie in a person's answers only show when scoring. `own` are the
# user's own indices.
index_reasons <- function(x, by, own = list()) {
  # The reason why an input does not serve at this level, NULL if it does.
  lacking <- list(
    order = switch(x$order$status,
                   "not stated" = "presented order not stated (`order`)",
                   unknown = "presented order unknown"),
    reverse = if (is.null(x$reverse)) "reverse-keyed items not stated (`reverse`)",
    scales = lacking_scales(x$scales, by, x$order$position),
    seconds = if (is.null(x$seconds)) {
      "times not stated (`seconds`)"
    } else if (by != "person" && x$seconds$unit != "item") {
      "needs times per item"
    }
  )
  level <- switch(by, third = lacking$order,
                  scale = if (is.null(x$scales)) lacking$scales)
  combine <- function(...) {
    why <- unique(c(level, ...))
    if (length(why) == 0L) NA_character_ else paste(why, collapse = "; ")
  }
  reasons <- vapply(seq_len(nrow(index_table)), function(i) {
    combine(unlist(lacking[names(lacking)[unlist(index_table[i, names(lacking)])]]))
  }, character(1L))
  differs <- if (by == "third" && is.matrix(x$order$position)) "the order differs between persons"
  c(stats::setNames(reasons, index_table$index),
    vapply(own, function(o) combine(if (o$keyed) lacking$reverse, differs), character(1L)))
}

suspicious_ends <- function(own = list()) {
  c(stats::setNames(index_table$suspicious, index_table$index),
    vapply(own, `[[`, character(1L), "suspicious"))
}

# rpr correlates half scores across scales; with two scales the correlation is always 1 or -1.
# With an order per person, the thirds differ between persons and are looked at when scoring.
lacking_scales <- function(scales, by, position) {
  if (is.null(scales)) {
    "scales not stated (`scales`)"
  } else if (by == "scale") {
    "not defined within one scale"
  } else if (sum(table(scales) >= 2L) < 3L) {
    "needs at least 3 scales with 2 or more items"
  } else if (by == "third" && !is.null(position) && !is.matrix(position)) {
    per_third <- table(scales[presented_items(position)], thirds(length(scales)))
    if (all(colSums(per_third >= 2L) < 3L)) "no third has 2 items of each of 3 scales"
  }
}

# The third each position belongs to; earlier thirds are one longer if J is no multiple of 3.
thirds <- function(n_items) {
  rep(1:3, n_items %/% 3L + (1:3 <= n_items %% 3L))
}
