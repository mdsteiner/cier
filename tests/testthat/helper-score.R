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
  # The items-frame demotion warning is muffled here and nowhere else. This wrapper exists
  # to exercise ONE index's kernel, and several of those tests deliberately hand in a
  # malformed frame to prove the index raises a typed error -- where cier_prepare()'s notice
  # that it demoted the frame is a true statement about a fixture rather than the thing under
  # test. Muffling it keeps the suite's warning count meaningful; the warning itself is
  # asserted directly in test-cier-prepare.R, which is the module that owns it.
  out <- withCallingHandlers(
    cier_score(
      responses, items, methods = method,
      control = if (length(control)) stats::setNames(list(control), method) else list(),
      ...
    ),
    cier_warning_items_unusable = function(w) invokeRestart("muffleWarning")
  )
  list(value = unname(out$value[, 1L]), reason = unname(out$reason[, 1L]),
       certified = unname(out$certified[, 1L]),
       diagnostics = out$diagnostics[[1L]], record = out)
}

value_of <- function(...) score_of(...)$value

reason_of <- function(...) score_of(...)$reason

# The bundled BFI's own items frame: five scales from the item names, `_R` for the keying,
# a five-point width. Shared because two test files were deriving the scale label
# differently from the same names -- EX/AG/CO/NE/OP against EX/AG/CON/NEU/OP -- so a
# per-scale expectation moved between files was not describing the same blocks.
bfi_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = substr(sub("^v_BFI_", "", nm), 1L, 2L),
             reverse_keyed = grepl("_R$", nm), max = 5L, stringsAsFactors = FALSE)
}
