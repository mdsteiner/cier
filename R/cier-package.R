#' cier: detect careless and insufficient effort responding
#'
#' Screening a data set takes six steps:
#' 1. [cier_prepare()] checks your data and shows which indices can be computed.
#' 2. [cier_score()] computes the indices.
#' 3. [cier_find_cutoff()] finds the cut-offs by one or more rules, such as [cut_share()].
#' 4. [cier_flag()] flags the scores beyond the cut-offs.
#' 5. [cier_act()] removes the flagged persons or parts of their answers.
#' 6. [cier_sensitivity()] shows how this changes your results.
#'
#' @section Missing scores:
#' By default, [cier_score()] leaves out the column of an index that cannot be computed from what
#' you stated in [cier_prepare()]. Print the object from [cier_prepare()] to see why. If you ask
#' for such an index by name, its column is there and all `NA`. If none of the requested indices
#' can be computed, you get an error.
#'
#' In all other columns, a score is `NA` if it cannot be computed for this person, e.g. because of
#' too few answers. `$reasons` in the result of [cier_score()] says why for every `NA`.
#'
#' @useDynLib cier, .registration = TRUE
#' @keywords internal
"_PACKAGE"
