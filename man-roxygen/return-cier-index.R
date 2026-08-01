#' @return A `cier_index`: a list with per-respondent `value` (numeric, `NA` on
#'   abstention) and `flagged` (logical) vectors plus the `method`, `cutoff`, and
#'   `direction` metadata. Use [as.data.frame()][as.data.frame.cier_index] for a
#'   tidy data frame and `print()` for a summary. Whenever `cutoff` is `NA` nobody
#'   was evaluated, so every `flagged` entry is `NA` rather than `FALSE` -- either
#'   because the resolver could not find a cutoff, or because `cutoff = "none"` asked
#'   for none (which raises no cutoff warning either).
