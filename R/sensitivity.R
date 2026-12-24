#' Show what an action changes
#'
#' Compares results from all data with those after one or more actions. For excluded persons, it
#' also shows how much the results change if as many persons are removed at random.
#'
#' @param ... One or more objects from [cier_act()], based on the same data. Names, as in
#'   `cier_sensitivity(strict = d1, loose = d2)`, label them in the output.
#' @param statistic What to compare: one or more of `"mean"`, `"sd"`, `"cor"` (correlations
#'   between scales), `"alpha"` and `"item_rest"` (correlation of an item with the other items of
#'   its scale), by default all of them. Or a function that gets the answers as a person x item
#'   matrix and returns one or several numbers, `NA` if it finds no result.
#' @param draws Number of random removals, at least 19.
#' @param seed Whole number that makes the random removals reproducible. By default, R's current
#'   random numbers are used.
#'
#' @details
#' All statistics use reverse-scored answers. The score of a scale is the mean of the answers that
#' are there. Correlations and the covariances behind alpha use everybody who has both values.
#' `"cor"` needs two scales, `"alpha"` and `"item_rest"` a scale with two items.
#'
#' A function of your own gets raw answers if `reverse` was not stated in [cier_prepare()]. The row
#' names of its matrix are the row numbers in the data given to [cier_prepare()], so it can use
#' other variables as well (see Examples).
#'
#' `rank` is the place of the difference among those of the random removals, ignoring the sign,
#' from 1 (none of them changed the result as much) to `draws + 1`. Divided by `draws + 1`, it is
#' the p value of a Monte Carlo test \bibcitep{hope1968}. `random_95` is the difference that 95% of
#' them do not exceed. A small rank says that the removed persons differ from the others. It does
#' not say that the result became more accurate: excluding persons with extreme but honest answers
#' changes it as well. With many statistics, some ranks are small by chance. Random removals
#' without a result (`na_draws`) count as larger differences, so the rank can be too high.
#'
#' With `action = "partial"`, there is no random removal, and the statistics use the answers that
#' are left. Methods for missing data, such as full information maximum likelihood, can give other
#' results.
#'
#' @return An object of class `cier_sensitivity`, a list with
#'   * `statistics`: data frame with one row per action and statistic. `of` is the scale, pair of
#'     scales or item, `all_data` and `cleaned` are the results without and with the action.
#'   * `actions`: data frame with the number of persons or blocks (`units`) and how many of them
#'     were `removed`.
#'   * `draws`: as above.
#' @references \bibshow{*}
#' @export
#' @examples
#' bfi <- bfi_careless[, 1:44]
#' reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
#' x <- cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
#' f <- cier_flag(cier_find_cutoff(cier_score(x, seed = 1), cut_share()))
#' d <- cier_act(f)
#' cier_sensitivity(d, seed = 1)
#'
#' # A result of your own, here with a variable that is not part of the questionnaire
#' bogus <- bfi_careless$v_Bogus_Item
#' extraversion <- grep("EX", names(bfi))
#' with_bogus <- function(answers) {
#'   rows <- as.integer(rownames(answers))
#'   c(r_bogus = cor(rowMeans(answers[, extraversion]), bogus[rows], use = "complete.obs"))
#' }
#' cier_sensitivity(d, statistic = with_bogus, draws = 199, seed = 1)
cier_sensitivity <- function(..., statistic = NULL, draws = 999, seed = NULL) {
  call <- rlang::current_env()
  actions <- check_actions(list(...), call)
  if (!rlang::is_integerish(draws, n = 1L, finite = TRUE) || draws < 19) {
    cier_abort("cier_error_input", "{.arg draws} must be a whole number of at least 19.",
               data = list(arg = "draws"), call = call)
  }
  check_seed(seed, call)
  x <- actions[[1L]]$x
  if (!is.function(statistic)) {
    statistic <- check_statistic(statistic, x, call)
  } else if (is.null(x$reverse)) {
    cier_inform("cier_message_sensitivity", c(
      "!" = "{.arg reverse} was not stated in {.fn cier_prepare}, so {.arg statistic} gets \\
             the raw answers."
    ))
  }
  answers <- keyed_answers(x)
  n <- nrow(answers)
  label <- NULL
  compute <- function(answers, weights) {
    if (is.function(statistic)) {
      own_statistics(statistic, answers, weights, label$statistic, call)
    } else {
      scale_statistics(answers, x$scales, statistic, weights)
    }
  }
  everybody <- matrix(1, n, 1L)
  before <- compute(answers, everybody)
  # NULL as long as a function has given no result: how many values it returns is not known yet.
  label <- before$label
  after <- list()
  for (name in names(actions)) {
    d <- actions[[name]]
    after[[name]] <- if (d$action == "partial") {
      compute(replace(answers, d$mask, NA), everybody)
    } else {
      compute(answers, matrix(1 * d$kept))
    }
    label <- label %||% after[[name]]$label
  }
  label <- label %||% data.frame(statistic = "value1", of = "")
  all_data <- rep_len(before$value, nrow(label))
  units <- answered_units(x, "person")
  drawn <- if (any(vapply(actions, `[[`, "", "action") == "exclude")) {
    with_local_seed(seed, function() removal_orders(units, draws))
  }
  results <- lapply(names(actions), function(name) {
    d <- actions[[name]]
    cleaned <- rep_len(after[[name]]$value, nrow(label))
    placed <- list(random_95 = NA_real_, rank = NA_real_, na_draws = NA_real_)
    k <- if (d$action == "exclude") sum(d$removed[units]) else 0L
    if (k > 0L && !all(is.na(cleaned - all_data))) {
      weights <- matrix(1, n, draws)
      weights[cbind(c(drawn[seq_len(k), ]), rep(seq_len(draws), each = k))] <- 0
      random <- compute(answers, weights)$value
      placed <- rank_change(all_data, cleaned - all_data, random - all_data)
    }
    data.frame(action = name, label, all_data = all_data, cleaned = cleaned,
               difference = cleaned - all_data, placed, row.names = NULL)
  })
  summary <- data.frame(action = names(actions), type = vapply(actions, `[[`, "", "action"),
                        by = vapply(actions, `[[`, "", "by"),
                        units = vapply(actions, function(d) length(d$removed), 1L),
                        removed = vapply(actions, function(d) sum(d$removed), 1L),
                        row.names = NULL)
  structure(list(statistics = do.call(rbind, results), actions = summary, draws = draws),
            class = "cier_sensitivity")
}

# before, change: one value per statistic; random: change per statistic x draw. The same removal
# can differ by floating-point noise, so almost equal changes count as equal. A draw without a
# result counts as a larger change, so that it never makes the rank smaller.
rank_change <- function(before, change, random) {
  change <- abs(change)
  random <- abs(random)
  na_draws <- rowSums(is.na(random))
  noise <- 1e-9 * pmax(change, apply(cbind(0, random), 1L, max, na.rm = TRUE)) +
    1e-13 * abs(before)
  random[is.na(random)] <- Inf
  place <- ceiling(.95 * (ncol(random) + 1))
  random_95 <- apply(random, 1L, function(v) sort(v)[place])
  list(random_95 = ifelse(is.na(change) | is.infinite(random_95), NA, random_95),
       rank = 1 + rowSums(random >= change - noise),
       na_draws = ifelse(is.na(change), NA, na_draws))
}

statistics <- c("mean", "sd", "cor", "alpha", "item_rest")

check_statistic <- function(statistic, x, call) {
  asked <- statistic %||% statistics
  if (!is.character(asked) || length(asked) == 0L || !all(asked %in% statistics)) {
    cier_abort("cier_error_input", "{.arg statistic} must be a function or name some of \\
               {.val {statistics}}.", data = list(arg = "statistic"), call = call)
  }
  lacking <- c("scales", "reverse")[c(is.null(x$scales), is.null(x$reverse))]
  if (length(lacking) > 0L) {
    cier_abort("cier_error_input", c(
      "The statistics need {.arg {lacking}}, which {.fn cier_prepare} was not told.",
      i = "State {cli::qty(lacking)}{?it/them} there, or give a function as {.arg statistic}."
    ), data = list(arg = "statistic", lacking = lacking), call = call)
  }
  sizes <- table(x$scales)
  possible <- c(TRUE, TRUE, length(sizes) > 1L, any(sizes > 1L), any(sizes > 1L))
  without <- setdiff(statistic, statistics[possible])
  if (length(without) > 0L) {
    cier_abort("cier_error_input", "{.val {without}} need{?s/} \\
               {if ('cor' %in% without) 'two scales' else 'a scale with two items'}.",
               data = list(arg = "statistic"), call = call)
  }
  intersect(statistics[possible], asked)
}

# Named list of actions on the same data.
check_actions <- function(actions, call) {
  other <- !vapply(actions, inherits, NA, "cier_action")
  if (length(actions) == 0L || any(other)) {
    named <- setdiff(rlang::names2(actions)[other], "")
    cier_abort("cier_error_input", c(
      "{.arg ...} must be objects from {.fn cier_act}.",
      x = if (length(named) > 0L) "{.arg {named}} {?is/are} not.",
      i = "Give the other arguments by their full names: {.arg statistic}, {.arg draws}, \\
           {.arg seed}."
    ), data = list(arg = "...", names = named), call = call)
  }
  what <- c("responses", "scales", "reverse", "range")
  same <- vapply(actions, function(d) identical(d$x[what], actions[[1L]]$x[what]), NA)
  if (!all(same)) {
    cier_abort("cier_error_input", "All actions must be based on the same data.",
               data = list(arg = "..."), call = call)
  }
  given <- rlang::names2(actions)
  default <- vapply(actions, function(d) {
    paste0(d$rule, if (d$by != "person") paste(" per", d$by))
  }, "")
  names(actions) <- ifelse(given == "", default, given)
  if (anyDuplicated(names(actions)) > 0L) {
    cier_abort("cier_error_input", c(
      "Every action needs its own name.",
      i = "Name them, e.g. {.code cier_sensitivity(strict = d1, loose = d2)}."
    ), data = list(arg = "..."), call = call)
  }
  actions
}

# Both functions below return `label`, a data frame with one row per statistic, and `value`, a
# matrix with one column per column of `weights`: 1 for persons in the sample, 0 for others.
# labels: names of what `fun` returned before, NULL if it has not given a result yet.
own_statistics <- function(fun, answers, weights, labels, call) {
  rownames(answers) <- seq_len(nrow(answers))
  value <- apply(weights, 2L, simplify = FALSE, function(w) {
    out <- fun(answers[w == 1, , drop = FALSE])
    if (!is.numeric(out) && !all(is.na(out)) || length(out) == 0L) {
      cier_abort("cier_error_input", "{.arg statistic} must return numbers, not \\
                 {.cls {class(out)}}.", data = list(arg = "statistic"), call = call)
    }
    if (length(out) == 1L && is.na(out)) { # no result, whatever it is called otherwise
      return(rep(NA_real_, max(1L, length(labels))))
    }
    given <- rlang::names2(out)
    given <- ifelse(given == "", paste0("value", seq_along(out)), given)
    labels <<- labels %||% given
    if (!identical(given, labels)) {
      cier_abort("cier_error_input", "{.arg statistic} must always return the same values in the \\
                 same order.", data = list(arg = "statistic"), call = call)
    }
    as.numeric(out)
  })
  value <- do.call(cbind, value)
  list(label = if (!is.null(labels)) data.frame(statistic = labels, of = ""),
       value = replace(value, !is.finite(value), NA))
}

# All samples at once with matrix products, which takes a fraction of the time of a loop over
# hundreds of random removals.
scale_statistics <- function(answers, scales, statistic, weights) {
  labels <- unique(scales)
  items <- lapply(rlang::set_names(labels), function(s) which(scales == s))
  long <- items[lengths(items) > 1L]
  score <- matrix(vapply(items, function(j) {
    rowMeans(answers[, j, drop = FALSE], na.rm = TRUE)
  }, numeric(nrow(answers))), nrow(answers))
  pairs <- which(upper.tri(diag(length(labels))), arr.ind = TRUE)
  in_long <- sort(unlist(long, use.names = FALSE))
  value <- list(
    mean = function() {
      given <- !is.na(score)
      crossprod(replace(score, !given, 0), weights) / crossprod(1 * given, weights)
    },
    sd = function() sqrt(pmax(covariance(score, score, weights), 0)),
    cor = function() {
      correlation(score[, pairs[, 1L], drop = FALSE], score[, pairs[, 2L], drop = FALSE], weights)
    },
    alpha = function() {
      do.call(rbind, lapply(long, function(j) cronbach_alpha(answers[, j, drop = FALSE], weights)))
    },
    item_rest = function() {
      rest <- vapply(in_long, function(j) {
        rowMeans(answers[, setdiff(which(scales == scales[j]), j), drop = FALSE], na.rm = TRUE)
      }, numeric(nrow(answers)))
      correlation(answers[, in_long, drop = FALSE], matrix(rest, nrow(answers)), weights)
    }
  )
  of <- list(mean = labels, sd = labels,
             cor = paste(labels[pairs[, 1L]], labels[pairs[, 2L]], sep = " ~ ", recycle0 = TRUE),
             alpha = names(long), item_rest = colnames(answers)[in_long])
  value <- do.call(rbind, lapply(value[statistic], function(f) f()))
  list(label = data.frame(statistic = rep(statistic, lengths(of[statistic])),
                          of = unlist(of[statistic], use.names = FALSE)),
       value = replace(value, !is.finite(value), NA))
}

# Covariance of each column of `a` with the same column of `b`, from persons who have both.
covariance <- function(a, b, weights) {
  both <- !is.na(a) & !is.na(b)
  # Centred, because the difference of two large sums would lose digits.
  a <- replace(sweep(a, 2L, colMeans(a, na.rm = TRUE)), !both, 0)
  b <- replace(sweep(b, 2L, colMeans(b, na.rm = TRUE)), !both, 0)
  n <- crossprod(1 * both, weights)
  out <- (crossprod(a * b, weights) - crossprod(a, weights) * crossprod(b, weights) / n) / (n - 1)
  # What varies in all data can be constant among the rest; noise must not look like variance.
  replace(out, abs(out) < 1e-10 * sqrt(colMeans(a^2) * colMeans(b^2)), 0)
}

correlation <- function(a, b, weights) {
  a <- replace(a, is.na(b), NA)
  b <- replace(b, is.na(a), NA)
  variances <- covariance(a, a, weights) * covariance(b, b, weights)
  covariance(a, b, weights) / sqrt(replace(variances, variances <= 0, NA))
}

# From pairwise covariances, which differ in their persons. What belongs to the persons left out is
# subtracted from the sums of all, because these are usually few.
cronbach_alpha <- function(answers, weights) {
  p <- ncol(answers)
  given <- 1 * !is.na(answers)
  answers <- replace(sweep(answers, 2L, colMeans(answers, na.rm = TRUE)), given == 0, 0)
  products <- crossprod(answers)
  sums <- crossprod(answers, given) # of the column variable, over those who answered the row's
  n <- crossprod(given)
  apply(weights, 2L, function(w) {
    a <- answers[w == 0, , drop = FALSE]
    g <- given[w == 0, , drop = FALSE]
    m <- sums - crossprod(a, g)
    n <- n - crossprod(g)
    covariances <- (products - crossprod(a) - m * t(m) / n) / (n - 1)
    total <- sum(covariances)
    alpha <- p / (p - 1) * (1 - sum(diag(covariances)) / total)
    # Not finite if fewer than two persons are left who answered both items of a pair.
    if (is.finite(total) && total >= 1e-10) alpha else NA
  })
}

#' @export
print.cier_sensitivity <- function(x, ...) {
  cat("<cier_sensitivity>\n")
  # One line per item would hide the rest.
  hidden <- x$statistics$statistic == "item_rest" & any(x$statistics$statistic != "item_rest")
  for (i in seq_len(nrow(x$actions))) {
    action <- x$actions[i, ]
    done <- paste(unit_text(action$by), if (action$type == "exclude") "excluded" else "set to NA")
    cat("\n", action$action, ": ", action$removed, " of ", action$units, " ", done, "\n", sep = "")
    shown <- x$statistics[x$statistics$action == action$action & !hidden, -1L]
    for (column in c("all_data", "cleaned", "difference", "random_95")) {
      shown[[column]] <- ifelse(is.na(shown[[column]]), "", format_each(shown[[column]], 3L))
    }
    if (all(is.na(shown$rank))) {
      shown$random_95 <- shown$rank <- NULL
    }
    if (all(shown$na_draws %in% c(0L, NA))) {
      shown$na_draws <- NULL
    }
    print(shown, row.names = FALSE)
  }
  if (any(hidden)) {
    cat("\nCorrelations of items with their scale (item_rest) are in $statistics.\n")
  }
  if (!all(is.na(x$statistics$rank))) {
    cat("\nrank: place of the difference among ", x$draws, " random removals of as many persons ",
        "(1 = largest\nof ", x$draws + 1, "). A small rank says that the result changed more than ",
        "by chance, not that it improved.\n", sep = "")
  }
  if (any(x$statistics$na_draws > 0L, na.rm = TRUE)) {
    cat("na_draws: random removals without a result. They count as larger differences, so the rank",
        "\ncan be too high.\n")
  }
  if (any(x$actions$type == "partial")) {
    cat("\nPartial: from the answers that are left. Methods for missing data can give other",
        "results.\n")
  }
  invisible(x)
}
