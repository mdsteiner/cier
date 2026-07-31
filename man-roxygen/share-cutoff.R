#' @param share Optional share of the sample to cut -- the tail mass of the
#'   empirical percentile cutoff, a number in `(0, 1)`; `NULL` (default) uses
#'   `0.05`. It is a review budget, not an error rate: the cutoff is a quantile of
#'   *these* scores, so it cuts that share of this sample whatever the sample's
#'   quality, and controls no false-positive rate. Ties at the cutoff push the
#'   realised flag rate above `share`. Mutually exclusive with <%= rivals %>.
