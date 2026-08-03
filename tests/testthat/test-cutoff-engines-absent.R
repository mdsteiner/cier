# The absent-engine tier: every Suggests-backed selector, run on an installation that does
# not have its engine.
#
# The rule this file enforces, for all of them at once rather than once per selector file:
# an uninstalled package is a reason not to evaluate anyone, never an error. A missing
# engine is an `engine_unavailable` abstention with an NA cutoff and NA flags, the
# degenerate-data abstentions still come out under their own names because they run BEFORE
# the engine guard, and cier_screen() still returns a screen.
#
# The tier is driven off `cier_cutoff_specs()$engine`, so a selector added with an engine
# is covered here the day it lands rather than the day someone remembers to add it. Two
# things are switched off together: `has_engine()`, the seam every kernel asks, AND the
# engine entry points themselves -- booby-trapped to error if they are ever reached. Mocking
# only the seam would pass a kernel that called its engine somewhere the guard does not
# cover, which is exactly the bug the guard exists to prevent.
#
# The two engine-backed GATES (diptest, mclust) are not selectors and are not in that
# registry column, so they carry the same contract in their own files -- test-gate-dip.R
# and test-gate-bic.R for the kernels, test-gate.R for what an unrunnable gate does to the
# cut it was meant to license.

# The engine call each selector would make on its fitted path, and a score vector that
# WOULD resolve if the engine were there. Extend the fixture, not the loop: a new
# engine-backed selector fails the coverage check below until it is listed.
engine_traps <- function() {
  list(
    robustbase = list(mc = function(...) stop("engine touched")),
    evd = list(fpot = function(...) stop("engine touched")),
    changepoint = list(cpt.mean = function(...) stop("engine touched"),
                       cpts = function(...) stop("engine touched")),
    locfdr = list(locfdr = function(...) stop("engine touched"))
  )
}

engine_fixtures <- function() {
  withr::with_seed(20260808L, {
    list(
      adjbox = as.numeric(1:200),
      gpd = stats::rexp(400L, rate = 2),
      pelt = c(stats::rnorm(300L), stats::rnorm(30L, 4)),
      locfdr = c(stats::rnorm(400L), stats::rnorm(60L, 4))
    )
  })
}

# Replace every engine binding with a trap, for the duration of the caller's frame.
local_engines_trapped <- function(envir = parent.frame()) {
  for (pkg in names(engine_traps())) {
    if (!requireNamespace(pkg, quietly = TRUE)) next
    do.call(testthat::local_mocked_bindings,
            c(engine_traps()[[pkg]], list(.package = pkg, .env = envir)))
  }
  invisible(NULL)
}

engine_selectors <- function() {
  specs <- cier_cutoff_specs()
  specs$method[!is.na(specs$engine)]
}

test_that("the fixture covers every engine-backed selector the registry declares", {
  # If this fails, a selector gained an engine and nothing below is testing it.
  expect_setequal(engine_selectors(), names(engine_fixtures()))
  specs <- cier_cutoff_specs()
  expect_setequal(specs$engine[!is.na(specs$engine)], names(engine_traps()))
})

test_that("every engine-backed selector abstains rather than erroring without its engine", {
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  local_engines_trapped()
  fixtures <- engine_fixtures()
  for (method in engine_selectors()) {
    values <- fixtures[[method]]
    for (direction in cier_flag_directions()) {
      info <- paste(method, direction)
      # Through the real dispatcher, not a hand-built argument bundle: the bundle is
      # resolve_cutoff_record()'s to assemble, and a copy of it here would go stale the
      # moment it gains a field while this file kept passing.
      resolve <- function() {
        resolve_cutoff_record(values = values, direction = direction, method = method)
      }
      expect_warning(record <- resolve(),
                     class = "cier_warning_insufficient_items", info = info)
      expect_identical(record$cutoff, NA_real_, info = info)
      # An abstaining selector walked no curve it can stand behind, engine or no engine.
      expect_identical(record$grid, NA_character_, info = info)
      expect_identical(record$n_grid, NA_integer_, info = info)
      # And the abstention is reported under the one status that says the cause is the
      # installation rather than the data.
      w <- tryCatch(resolve(), cier_warning_insufficient_items = function(w) w)
      expect_identical(cier_condition_data(w)$status, "engine_unavailable", info = info)
      # Nobody is evaluated, so nobody is cleared.
      expect_identical(apply_flag(values, record$cutoff, direction),
                       rep(NA, length(values)), info = info)
    }
  }
})

test_that("the degenerate-data abstentions still run first, and under their own names", {
  # The half of the contract that keeps `engine_unavailable` a statement about the fit
  # rather than about the machine: an installation without the engines still resolves --
  # or declines for a data reason -- every case that never needed one.
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  local_engines_trapped()
  cases <- list(
    list(method = "adjbox", values = as.numeric(1:4), status = "too_few_scores"),
    list(method = "adjbox", values = rep(3, 20L), status = "constant_scores"),
    list(method = "gpd", values = as.numeric(1:20), status = "too_few_scores"),
    list(method = "gpd", values = rep(3, 200L), status = "constant_scores"),
    list(method = "pelt", values = as.numeric(1:9), status = "too_few_scores"),
    list(method = "pelt", values = rep(3, 40L), status = "constant_scores"),
    list(method = "locfdr", values = as.numeric(1:20), status = "too_few_scores"),
    list(method = "locfdr", values = rep(3, 400L), status = "constant_scores")
  )
  for (case in cases) {
    w <- tryCatch(
      resolve_cutoff_record(values = case$values, direction = "upper",
                            method = case$method),
      cier_warning_insufficient_items = function(w) w
    )
    expect_identical(cier_condition_data(w)$status, case$status,
                     info = paste(case$method, case$status))
  }
})

test_that("the registry declares an engine exactly where a selector can abstain for one", {
  specs <- cier_cutoff_specs()
  for (method in engine_selectors()) {
    row <- specs[specs$method == method, ]
    expect_true("engine_unavailable" %in% split_registry_field(row$abstains),
                info = method)
  }
  # The invariant the registry validates, from the other side: an abstention with no
  # engine could never fire.
  bad <- specs
  bad$abstains[bad$method == "otsu"] <-
    paste0(bad$abstains[bad$method == "otsu"], ";engine_unavailable")
  expect_error(validate_cier_cutoff_specs(bad), class = "cier_error_state")
})

test_that("a screen survives an installation with none of the engines", {
  # End to end: a battery-wide spec naming an engine-backed rule leaves every index
  # unresolved rather than aborting the screen, and says so once per index.
  resp <- as.matrix(bfi_careless[seq_len(150L), 1:44])
  storage.mode(resp) <- "double"
  nm <- names(bfi_careless)[1:44]
  items <- data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
                      reverse_keyed = grepl("_R$", nm), max = 5L,
                      stringsAsFactors = FALSE)
  local_mocked_bindings(has_engine = function(pkg) FALSE)
  local_engines_trapped()
  screen <- suppressWarnings(
    cier_screen(resp, items, methods = c("cier_lazr", "cier_longstring"), seed = 1,
                cutoff = cier_cutoff("pelt"))
  )
  expect_s3_class(screen, "cier_screen")
  for (index in screen$indices) {
    expect_identical(index$cutoff, NA_real_)
    expect_identical(index$cutoff_method, "pelt")   # the strategy it TRIED is kept
    expect_true(all(is.na(index$flagged)))
    expect_false(is_score_only(index))
  }
  expect_true(all(c("cier_lazr", "cier_longstring") %in% screen$unresolved$method))
})
