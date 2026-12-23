#' cier: detect careless and insufficient effort responding
#'
#' Start with [cier_prepare()], which checks your data and shows which indices can be
#' computed. [cier_score()] computes them. An index that cannot be computed is `NA` with a
#' reason, never `0` or `FALSE`.
#'
#' @useDynLib cier, .registration = TRUE
#' @keywords internal
"_PACKAGE"
