#' Find the cut-offs of one or more rules
#'
#' Applies rules such as [cut_share()] to the scores and returns the cut-offs. Nobody is flagged
#' yet; that is what [cier_flag()] does.
#'
#' @param scores Object from [cier_score()]. Its scores may be sorted. Persons may be left out only
#'   if the scores are per person; scores per scale or third must be complete.
#' @param rules A rule (see [cut_rules]) or a named list of rules, to compare them.
#' @param seed Whole number that makes [cut_bootstrap()] reproducible for scales and thirds; all
#'   other rules involve no chance. By default, R's current random numbers are used.
#'
#' @details
#' Scores per scale or third are cut together: all person x block scores form one pool, in which
#' the composites are standardised and the cut-off is found. `longstring` is then divided by the
#' number of items in the block, so that blocks of different length can be compared.
#'
#' A composite uses the indices that were scored for a person. An index with the same value for
#' everybody is left out, unless this holds for all indices of the composite.
#'
#' @return An object of class `cier_cutoffs`, a list with
#'   * `cutoffs`: data frame with one row per rule and score. `indices` are the indices behind
#'     the score, `compare` and `cutoff` say which values are flagged. `nominal` is the share of
#'     the sample the rule aims at, `alpha` the share of careful persons. If `n_indices` is not
#'     `NA`, the row is for persons with that many scored indices. A `cutoff` that is infinite
#'     flags nobody, one that is `NA` could not be found; `note` says why.
#'   * `values`: data frame with the values that are compared with the cut-offs, including the
#'     composites and the z values of [cut_bootstrap()]. Scales and thirds are in the order of
#'     [cier_score()], even if `scores` was sorted. You may sort or filter the rows before
#'     [cier_flag()].
#'   * `n_indices`: matrix with the number of indices behind each value. Its row names are the
#'     person (and scale or third).
#'   * `flagged_at_cutoff`: for each [cut_bootstrap()] rule on scales or thirds, whether values
#'     exactly at the cut-off are flagged as well, drawn at random per person.
#'   * `by`, `x`: as in [cier_score()].
#' @export
#' @examples
#' bfi <- bfi_careless[, 1:44]
#' reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
#' x <- cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
#' s <- cier_score(x, seed = 1)
#' cier_find_cutoff(s, cut_share())
#'
#' # Several rules at once
#' k <- cier_find_cutoff(s, list(share = cut_share(.025), convention = cut_convention(),
#'                               long = cut_share(.05, index = "longstring")))
#' k
#' (f <- cier_flag(k))
#' # The answers of persons flagged by one rule
#' head(apply(bfi[which(f$flags$share), ], 1, paste, collapse = " "))
cier_find_cutoff <- function(scores, rules, seed = NULL) {
  call <- rlang::current_env()
  check_class(scores, "cier_score", "cier_score", call)
  if (inherits(seed, "cier_cut")) {
    cier_abort("cier_error_input", c(
      "Several rules must be in one list.",
      i = "For example {.code cier_find_cutoff(scores, list(cut_share(), cut_convention()))}."
    ), data = list(arg = "rules"), call = call)
  }
  check_seed(seed, call)
  rules <- check_rules(rules, scores, call)
  scores$scores <- without_empty_rows(scores$scores)
  if (scores$by != "person") {
    scores$scores <- in_block_order(scores, call)
  } else if (is.null(scores$scores[["person"]]) || anyDuplicated(scores$scores[["person"]]) > 0L) {
    cier_abort("cier_error_input", c(
      "{.arg scores} must have a column {.field person} with every person only once.",
      i = "Keep this column as it is; it is the row in the data."
    ), data = list(arg = "scores"), call = call)
  }
  cuttable <- cuttable_values(scores)
  # The same draw for all rules, so that a larger alpha never flags fewer persons.
  if (scores$by != "person" && any(vapply(rules, `[[`, "", "name") == "bootstrap")) {
    n <- nrow(scores$scores) / length(scores$n_items)
    chance <- with_local_seed(seed, function() stats::runif(n))
  }
  found <- lapply(rlang::set_names(names(rules)), function(name) {
    rule <- rules[[name]]
    out <- if (rule$name != "bootstrap") {
      list(cutoffs = do.call(rbind, lapply(rule$scores, find_one, rule = rule,
                                           cuttable = cuttable, scores = scores)))
    } else if (scores$by == "person") {
      bootstrap_persons(rule, cuttable)
    } else {
      bootstrap_blocks(rule, name, cuttable, scores, chance)
    }
    out$cutoffs <- cbind(rule = name, out$cutoffs)
    out
  })
  collect <- function(what) lapply(unname(found), `[[`, what)
  cutoffs <- do.call(rbind, collect("cutoffs"))
  value <- do.call(cbind, c(list(cuttable$value), collect("value")))
  n_indices <- do.call(cbind, c(list(cuttable$n_indices), collect("n_indices")))

  without <- cutoffs[is.na(cutoffs$cutoff), ]
  if (nrow(without) > 0L) {
    why <- paste0(without$rule, ", ", without$score, ": ", without$note)
    cier_inform("cier_message_cutoff", c("Not evaluated per {scores$by}:", why_bullets(why)),
                data = list(cutoffs = without))
  }
  used <- unique(cutoffs$score)
  # Columns the user added stay, unless cier_flag() would take them for the values computed here.
  units <- scores$scores[setdiff(names(scores$scores), colnames(value))]
  rownames(n_indices) <- unit_keys(units, scores$by)
  structure(list(cutoffs = cutoffs, values = cbind(units, value[, used, drop = FALSE]),
                 n_indices = n_indices[, used, drop = FALSE],
                 flagged_at_cutoff = Filter(Negate(is.null), lapply(found, `[[`,
                                                                    "flagged_at_cutoff")),
                 by = scores$by, x = scores$x), class = "cier_cutoffs")
}

# Filtering with `[` turns every NA in the condition into a row of NA.
without_empty_rows <- function(data) data[rowSums(!is.na(data)) > 0L, ]

# All blocks of person 1, 2, ... in the first scale or third, then in the next, because users may
# have sorted the scores.
in_block_order <- function(scores, call) {
  given <- scores$scores
  block <- match(given[[scores$by]], names(scores$n_items))
  n <- nrow(scores$reasons) / length(scores$n_items)
  person <- match(given[["person"]], seq_len(n))
  row <- match(seq_len(nrow(scores$reasons)), person + (block - 1L) * n)
  if (anyNA(row) || nrow(given) != length(row)) {
    cier_abort("cier_error_input", c(
      "{.arg scores} must have every {scores$by} of every person exactly once.",
      x = if (anyNA(row)) "{sum(is.na(row))} of {length(row)} are missing.",
      i = "Leave out persons or items in {.fn cier_prepare}, or filter the flags.",
      i = "Keep the columns {.field person} and {.field {scores$by}} as they are."
    ), data = list(arg = "scores"), call = call)
  }
  given <- given[row, ]
  given$person <- person[row]
  rownames(given) <- NULL
  given
}

# One string per person or block. With all digits, because paste() turns 100000 into "1e+05".
unit_keys <- function(units, by) {
  person <- units[["person"]]
  person <- if (is.double(person)) sprintf("%.17g", person) else as.character(person)
  if (by == "person") person else paste(person, units[[by]])
}

unit_text <- function(by) if (by == "person") "persons" else paste0("person x ", by, " blocks")

# The indices of the two composites. Time is in neither: it says how fast, not how.
composites <- list(invariability = c("longstring", "irv", "lazr"),
                   inconsistency = c("rpr", "person_total"))

# Everything a rule can cut, one column per index and composite. Rounded, because floating-point
# noise would otherwise break ties.
cuttable_values <- function(scores) {
  index <- colnames(scores$reasons)
  value <- as.matrix(scores$scores[index])
  if (scores$by != "person" && "longstring" %in% index) {
    per_block <- nrow(value) / length(scores$n_items)
    value[, "longstring"] <- value[, "longstring"] / rep(scores$n_items, each = per_block)
  }
  value <- round(value, 10L)
  n_indices <- 1L * !is.na(value)
  sign <- ifelse(scores$suspicious == "high", 1, -1)
  indices <- stats::setNames(index, index)
  for (name in names(composites)) {
    used <- intersect(composites[[name]], index)
    varies <- vapply(used, function(i) !is_constant(value[!is.na(value[, i]), i]), logical(1L))
    if (any(varies)) {
      used <- used[varies]
      z <- sweep(scale(value[, used, drop = FALSE]), 2L, sign[used], `*`)
    } else {
      z <- 0 * value[, used, drop = FALSE]
    }
    mean_z <- round(rowMeans(z, na.rm = TRUE), 10L)
    value <- cbind(value, replace(mean_z, is.nan(mean_z), NA))
    n_indices <- cbind(n_indices, rowSums(!is.na(z)))
    colnames(value)[ncol(value)] <- colnames(n_indices)[ncol(value)] <- name
    indices[name] <- paste(used, collapse = ", ")
    sign[name] <- 1
  }
  list(value = value, n_indices = n_indices, indices = indices, sign = sign)
}

find_one <- function(score, rule, cuttable, scores) {
  x <- cuttable$sign[[score]] * cuttable$value[, score]
  x <- x[!is.na(x)]
  cut <- if (length(x) == 0L) {
    cut_at(NA_real_, note = if (cuttable$indices[[score]] == "") {
      "none of its indices is in `scores`"
    } else {
      "nobody has a score"
    })
  } else {
    rule$find(x, score, scores)
  }
  cutoff_row(score, cuttable, cut)
}

cutoff_row <- function(score, cuttable, cut, alpha = NA_real_, n_indices = NA_integer_) {
  sign <- cuttable$sign[[score]]
  data.frame(score = score, indices = cuttable$indices[[score]], n_indices = n_indices,
             compare = paste0(if (sign == 1) ">" else "<", if (cut$inclusive) "="),
             cutoff = 0 + sign * cut$cutoff, nominal = cut$nominal, alpha = alpha,
             note = cut$note)
}

# A named list of rules, each with the `scores` it looks at. "each" becomes one rule per index.
check_rules <- function(rules, scores, call) {
  if (inherits(rules, "cier_cut")) {
    rules <- list(rules)
  }
  if (!is.list(rules) || length(rules) == 0L || !all(vapply(rules, inherits, NA, "cier_cut"))) {
    cier_abort("cier_error_input", "{.arg rules} must be a rule such as {.code cut_share()}, or \\
               a list of rules.", data = list(arg = "rules"), call = call)
  }
  given <- rlang::names2(rules)
  names(rules) <- ifelse(given == "", vapply(rules, `[[`, "", "name"), given)
  expanded <- list()
  for (name in names(rules)) {
    expanded <- c(expanded, expand_rule(rules[[name]], name, scores, call))
  }
  columns <- c("person", if (scores$by != "person") scores$by, names(expanded))
  if (anyDuplicated(columns) > 0L) {
    twice <- unique(columns[duplicated(columns)])
    cier_abort("cier_error_input", c(
      "Every rule needs its own name, and not that of a column.",
      x = "Used twice: {.val {twice}}.",
      i = "Name them, e.g. {.code list(strict = cut_share(.01), loose = cut_share(.05))}."
    ), data = list(arg = "rules", names = twice), call = call)
  }
  expanded
}

expand_rule <- function(rule, name, scores, call) {
  scored <- colnames(scores$reasons)
  each <- identical(rule$index, "each")
  composite <- identical(rule$index, "composites")
  able <- switch(rule$name, convention = names(conventions),
                 bootstrap = simulated_indices(rule, scores, call), scored)
  usable <- intersect(scored, able)
  wanted <- if (each || is.null(rule$index)) {
    usable
  } else if (composite) {
    if (any(unlist(composites) %in% scored)) names(composites)
  } else {
    if (all(rule$index %in% usable)) rule$index
  }
  if (length(wanted) == 0L) {
    one_is_enough <- each || composite || is.null(rule$index)
    needed <- if (composite) {
      unlist(composites)
    } else if (one_is_enough) {
      able
    } else {
      setdiff(rule$index, usable)
    }
    cier_abort("cier_error_input", c(
      paste("The rule {.val {name}} needs",
            if (one_is_enough) "{.or {.val {needed}}}," else "{.val {needed}},",
            "but {.arg scores} has only {.val {scored}}."),
      i = "Add the index in {.fn cier_score}. If it is missing there, printing the object from \\
           {.fn cier_prepare} shows why."
    ), data = list(arg = "rules", rule = name), call = call)
  }
  if (!each) {
    rule$scores <- wanted
    return(stats::setNames(list(rule), name))
  }
  stats::setNames(lapply(wanted, function(i) replace(rule, "scores", i)),
                  paste(name, wanted, sep = "_"))
}

#' @export
print.cier_cutoffs <- function(x, ...) {
  cat("<cier_cutoffs> per ", x$by, "\n", sep = "")
  shown <- x$cutoffs
  flagged_if <- paste(shown$compare, format_each(shown$cutoff, 3L))
  flagged_if[is.na(shown$cutoff)] <- "not evaluated"
  flagged_if[is.infinite(shown$cutoff)] <- "nobody"
  columns <- list(rule = shown$rule, score = shown$score,
                  n_indices = ifelse(is.na(shown$n_indices), "", shown$n_indices),
                  flagged_if = flagged_if, nominal = format_percent(shown$nominal),
                  alpha = format_percent(shown$alpha, 2L))
  used <- c(rep(TRUE, 2L), any(!is.na(shown$n_indices)), TRUE, any(!is.na(shown$nominal)),
            any(!is.na(shown$alpha)))
  print(as.data.frame(columns[used]), row.names = FALSE, right = FALSE)
  noted <- shown[!is.na(shown$note), ]
  if (nrow(noted) > 0L) {
    cat("", paste0(noted$rule, ", ", noted$score, ": ", noted$note), sep = "\n")
  }
  combined <- unique(shown[shown$score %in% names(composites) | startsWith(shown$score, "z_"),
                           c("score", "indices")])
  combined <- combined[combined$indices != "", ]
  if (nrow(combined) > 0L) {
    how <- ifelse(combined$score %in% names(composites), "mean", "largest")
    cat("", paste0(combined$score, ": ", how, " z value of ", combined$indices), sep = "\n")
  }
  cat("\nUse cier_flag() to apply the cut-offs.\n")
  invisible(x)
}

format_each <- function(x, digits) formatC(x, digits = digits, format = "f")

format_percent <- function(x, digits = 1L) {
  ifelse(is.na(x), "", paste0(format_each(100 * x, digits), "%"))
}
