# Reaching one scorer through cier_score(), which is the only way in: the scorers are
# internal and take a routed input bundle rather than a response matrix.
#
# Returns the one scored column unpacked into plain vectors, because that is the shape a
# per-method assertion wants -- the record's own shape (a one-column matrix per field) is
# the shape a caller with several methods wants, and is exercised in test-cier-score.R.
#
# `control` is the method's own argument list, spliced under its id; `...` carries the
# verb's arguments (`seed`, `seconds`, `page_seconds`, `items_per_page`).

score_of <- function(method, responses, items = NULL, control = list(), ...) {
  out <- cier_score(
    responses, items, methods = method,
    control = if (length(control)) stats::setNames(list(control), method) else list(),
    ...
  )
  list(value = unname(out$value[, 1L]), reason = unname(out$reason[, 1L]),
       certified = unname(out$certified[, 1L]),
       diagnostics = out$diagnostics[[1L]], record = out)
}

value_of <- function(...) score_of(...)$value

reason_of <- function(...) score_of(...)$reason
