#' @return A `cier_index`: a list with per-respondent `value` (numeric, `NA` on
#'   abstention) and `flagged` (logical) vectors plus the `method`, `cutoff`, and
#'   `direction` metadata. Use [as.data.frame()][as.data.frame.cier_index] for a
#'   tidy data frame and `print()` for a summary. With `cutoff = "none"` no cutoff
#'   is resolved: `cutoff` is `NA`, every `flagged` entry is `NA` (nobody was
#'   evaluated -- not `FALSE`), and no cutoff warning is raised.
