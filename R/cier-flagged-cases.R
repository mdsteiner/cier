#' Extract the flagged respondents
#'
#' Returns the 1-based row positions -- into the response matrix the flags were produced
#' from -- of the respondents a flagging result marked.
#'
#' @details
#' A respondent who could not be evaluated is never returned, so a short result can mean
#' the rule cleared those respondents or that nothing could speak to them. The two are
#' different answers and the flagging result tells them apart; an empty result in
#' particular is absent evidence, not evidence of attentiveness.
#'
#' @param x A flagging result.
#' @param ... Passed to methods.
#'
#' @return Integer vector of respondent row positions (ascending), `integer(0)` when none
#'   qualify.
#'
#' @family orchestration
#' @export
cier_flagged_cases <- function(x, ...) {
  UseMethod("cier_flagged_cases")
}

#' @rdname cier_flagged_cases
#' @export
cier_flagged_cases.default <- function(x, ...) {
  cier_abort(
    "cier_error_input",
    c("{.arg x} is not something {.fun cier_flagged_cases} can read flags from.",
      "x" = "Got {.cls {class(x)}}."),
    data = list(arg = "x"), call = rlang::current_env()
  )
}
