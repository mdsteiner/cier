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

tiny_screen <- function() {
  m <- matrix(rep_len(1:5, 60L), nrow = 12L)
  cier_screen(m, methods = "cier_irv")
}

# blocked_items() is the shared scale-blocked fixture (helper-split-half.R): two scales
# of three items, reverse-keying off (irrelevant to a validation failure).
keyed_items <- function(max = 5L) blocked_items(2L, 3L, max, reverse_keyed = FALSE)

# One cheap validation error per exported function, each raised inside that function's own
# frame. `cier_screen` gets the harder case: an error raised by a *member index*, which
# used to surface as `screen_call_index(m, responses, items, control[[m]])`.
error_cases <- list(
  cier_attention             = function() cier_attention("nope", list(1)),
  cier_audit                 = function() cier_audit(bad_matrix()),
  cier_autocorrelation       = function() cier_autocorrelation(bad_matrix()),
  cier_cutoff                = function() cier_cutoff("nope"),
  cier_even_odd              = function() cier_even_odd(bad_matrix(), keyed_items()),
  cier_flagged_cases         = function() cier_flagged_cases(1),
  cier_gate                  = function() cier_gate(stages = "nope"),
  cier_gnormed               = function() cier_gnormed(bad_matrix(), keyed_items()),
  cier_ht                    = function() cier_ht(bad_matrix(), keyed_items()),
  cier_irv                   = function() cier_irv(bad_matrix()),
  cier_lazr                  = function() cier_lazr(bad_matrix()),
  cier_longstring            = function() cier_longstring(bad_matrix()),
  cier_mahalanobis           = function() cier_mahalanobis(bad_matrix()),
  cier_page_time             = function() cier_page_time("nope", 2L),
  cier_person_total          = function() cier_person_total(bad_matrix()),
  cier_personal_reliability  = function() {
    cier_personal_reliability(bad_matrix(), keyed_items())
  },
  cier_psychant              = function() cier_psychant(bad_matrix()),
  cier_psychsyn              = function() cier_psychsyn(bad_matrix()),
  cier_psychsyn_critval      = function() cier_psychsyn_critval(bad_matrix()),
  cier_screen                = function() {
    # `max = 2` is below the observed responses, so the split-half range check aborts
    # inside cier_even_odd, several frames under the screen.
    cier_screen(matrix(rep_len(1:5, 72L), nrow = 12L), keyed_items(max = 2L))
  },
  cier_simulate              = function() cier_simulate(n = "twelve"),
  cier_synonym_pairs         = function() cier_synonym_pairs(bad_matrix()),
  cier_total_time            = function() cier_total_time("nope")
)

test_that("every exported function is covered by the attribution table", {
  skip_if_no_description("NAMESPACE not on disk (installed package)")
  ns <- readLines(file.path(cier_pkg_root(), "NAMESPACE"), warn = FALSE)
  exported <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", ns, value = TRUE))
  expect_setequal(exported, names(error_cases))
})

test_that("a validation error names its function and reads as one clean line", {
  # One pass over the table: both properties belong to the same condition object, and
  # raising each error twice buys nothing (`cier_screen` runs a real battery).
  for (fn in names(error_cases)) {
    err <- quiet_error(error_cases[[fn]])
    expect_s3_class(err, "cier_error")
    expect_identical(blamed_fn(err), fn, info = fn)
    msg <- conditionMessage(err)
    expect_false(grepl("\\", msg, fixed = TRUE), info = paste(fn, "::", msg))
    expect_false(grepl("\n", msg, fixed = TRUE), info = paste(fn, "::", msg))
  }
})

# cier_screen() has the package's largest validation surface, and none of it goes through
# the member-index re-raise -- these read the wrapper's own `call` convention directly.
test_that("cier_screen's own validators blame cier_screen", {
  m <- matrix(rep_len(1:5, 72L), nrow = 12L)
  it <- keyed_items()
  own <- list(
    methods    = function() cier_screen(m, it, methods = "nope"),
    control    = function() cier_screen(m, it, control = list(nope = list(share = 0.1))),
    control_arg = function() {
      cier_screen(m, methods = "cier_irv", control = list(cier_irv = list(zz = 1)))
    },
    vote_group = function() cier_screen(m, it, vote_group = c(bad = "g")),
    share        = function() cier_screen(m, it, share = 2),
    payload    = function() cier_screen(m, it, seconds = 1:3),
    pair       = function() cier_screen(m, it, page_seconds = matrix(1, 12L, 2L)),
    cutoff     = function() cier_screen(m, it, cutoff = "nope"),
    seed       = function() cier_screen(m, it, seed = "x")
  )
  for (nm in names(own)) {
    expect_identical(blamed_fn(quiet_error(own[[nm]])), "cier_screen", info = nm)
  }
})

test_that("re-pointing an index error to the screen keeps class, payload and bullets", {
  # The screen re-raises a member index's error under its own blame; the study reads
  # these conditions programmatically, so class and payload must not move.
  m <- matrix(rep_len(1:5, 72L), nrow = 12L)
  it <- keyed_items(max = 2L)
  direct <- quiet_error(function() cier_even_odd(m, it))
  via <- quiet_error(function() cier_screen(m, it))
  expect_identical(class(via), class(direct))
  expect_identical(via$data, direct$data)
  expect_identical(conditionMessage(via), conditionMessage(direct))
  # The bullets carry the actual diagnostic (which items, what to check). Re-raising
  # with a bare stop() would drop them from the console -- rlang formats an error at
  # abort() time, not at print time -- so pin that the screen's copy keeps every one.
  expect_identical(via$body[seq_along(direct$body)], direct$body)
  # ... plus the member that raised it, which the call no longer names.
  expect_match(paste(via$body, collapse = " "), "cier_even_odd", fixed = TRUE)
})

test_that("the S3 methods of cier_flagged_cases blame the generic, not the method", {
  # Literal cutoff: this test is about blame, not about resolving one.
  idx <- cier_irv(matrix(rep_len(1:7, 120L), nrow = 24L), cutoff = 1)
  warn <- tryCatch(cier_flagged_cases(idx, min_votes = 2L),
                   cier_warning_ignored_min_votes = function(w) w)
  expect_identical(blamed_fn(warn), "cier_flagged_cases")
  err <- quiet_error(function() cier_flagged_cases(tiny_screen(), min_votes = 0L))
  expect_identical(blamed_fn(err), "cier_flagged_cases")
})

test_that("a warning header carries no cli line continuation either", {
  # warn_two_scale_consistency's header is written with a `\` continuation. Unlike an
  # error, cli formats a warning eagerly, so its message is console-wrapped text --
  # newlines are cli's own wrapping, but a backslash would still be a leak.
  m <- matrix(rep_len(1:5, 72L), nrow = 12L)
  it <- data.frame(scale = rep(c("a", "b"), each = 3L), reverse_keyed = FALSE,
                   max = 5L, stringsAsFactors = FALSE)
  w <- tryCatch(cier_even_odd(m, it), cier_warning_two_scale_consistency = identity)
  expect_false(grepl("\\", conditionMessage(w), fixed = TRUE))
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
