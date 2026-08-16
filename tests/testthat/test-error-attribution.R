# Error attribution and message hygiene across the public surface.
#
# Two contracts a script reads programmatically, and a console reader relies on:
#
#   * a validation failure is blamed on the exported function the caller invoked -- not on
#     the caller's own frame (which names nothing at all), and not on an internal helper
#     the user has never heard of. Exported functions pass `call = rlang::current_env()`;
#     helpers keep `call = rlang::caller_env()` (R/conditions.R).
#   * `conditionMessage()` is one clean line. cli folds a `\`-at-end-of-line continuation
#     when it renders, but base's `conditionMessage.condition` wins the dispatch for a cier
#     condition and returns the raw header, so cier_abort() folds the template first.
#
# The table below is asserted to cover every export, so a new exported function without a
# case here fails rather than slipping through.

# The function an error blames, as a bare name (`cier::f()` reduces to `f`).
blamed_fn <- function(e) {
  cl <- conditionCall(e)
  if (is.null(cl)) {
    return(NA_character_)
  }
  head <- cl[[1L]]
  if (is.call(head)) head <- head[[length(head)]]   # cier::cier_irv -> cier_irv
  as.character(head)
}

quiet_error <- function(f) {
  tryCatch(suppressMessages(suppressWarnings(f())), error = function(e) e)
}

bad_matrix <- function() matrix(letters[1:12], nrow = 3L)

# blocked_items() is the shared scale-blocked fixture (helper-split-half.R): two scales
# of three items, reverse-keying off (irrelevant to a validation failure).
keyed_items <- function(max = 5L) blocked_items(2L, 3L, max, reverse_keyed = FALSE)

# One cheap validation error per exported function, each raised inside that function's
# own frame. `cier_score` gets the harder case: an error raised by a *scorer*, several
# frames under the verb the caller invoked, which must still be blamed on the verb.
error_cases <- list(
  cier_contaminate      = function() cier_contaminate(bad_matrix(), keyed_items()),
  cier_cutoff           = function() cier_cutoff("nope"),
  # The two cutting verbs are blamed for what a helper they delegate to rejects:
  # cier_find_cutoff() re-raises cier_cutoff()'s knob error under its own name, and
  # cier_flag() refuses a cutoff record that belongs to other scores.
  cier_find_cutoff      = function() cier_find_cutoff(as.numeric(1:20), direction = "up"),
  cier_flag             = function() cier_flag(as.numeric(1:20), "not a record"),
  cier_flagged_cases    = function() cier_flagged_cases(1),
  cier_perturb          = function() cier_perturb(slip = list(prevalence = 2)),
  cier_prepare          = function() cier_prepare(bad_matrix()),
  cier_psychsyn_critval = function() cier_psychsyn_critval(bad_matrix()),
  cier_score            = function() {
    # `max = 2` is below the observed responses, so the split-half range check aborts
    # inside the even-odd scorer, several frames under the verb.
    cier_score(matrix(rep_len(1:5, 72L), nrow = 12L), keyed_items(max = 2L),
               methods = "cier_even_odd")
  },
  cier_simulate         = function() cier_simulate(n = "twelve"),
  cier_synonym_pairs    = function() cier_synonym_pairs(bad_matrix())
)

test_that("every exported function is covered by the attribution table", {
  skip_if_no_description("NAMESPACE not on disk (installed package)")
  ns <- readLines(file.path(cier_pkg_root(), "NAMESPACE"), warn = FALSE)
  exported <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", ns, value = TRUE))
  expect_setequal(exported, names(error_cases))
})

test_that("a validation error names its function and reads as one clean line", {
  # One pass over the table: both properties belong to the same condition object, and
  # raising each error twice buys nothing (`cier_score` runs a real scorer).
  for (fn in names(error_cases)) {
    err <- quiet_error(error_cases[[fn]])
    expect_s3_class(err, "cier_error")
    expect_identical(blamed_fn(err), fn, info = fn)
    msg <- conditionMessage(err)
    expect_false(grepl("\\", msg, fixed = TRUE), info = paste(fn, "::", msg))
    expect_false(grepl("\n", msg, fixed = TRUE), info = paste(fn, "::", msg))
  }
})





test_that("fold_continuations reproduces cli's own folding", {
  # cli drops the backslash, the newline and the following indent; any other hard break
  # collapses to a single space. Names (the bullet markers) survive.
  x <- c("head \\\n     tail", "i" = "bullet\\\n  joined", "x" = "plain\n   break")
  folded <- fold_continuations(x)
  expect_identical(unname(folded), c("head tail", "bulletjoined", "plain break"))
  expect_identical(names(folded), c("", "i", "x"))
  expect_identical(cli::format_message(folded), cli::format_message(x))
  expect_identical(fold_continuations(NULL), NULL)
})
