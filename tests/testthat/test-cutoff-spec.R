# The cutoff spec (cier_cutoff) and the selector registry (cier_cutoff_specs).
#
# Trust model: a spec must resolve to the SAME cutoff as the wrapper argument spelling
# the same rule -- that equivalence is what makes the spec a re-expression of the
# existing selectors rather than a second implementation of them. The registry's own
# columns are then checked against the code they describe (the resolver table, the
# provenance vocabulary, the abstention statuses the resolvers actually emit), so a row
# cannot claim a property nothing enforces.

spec_matrix <- function(n = 120L) {
  resp <- as.matrix(bfi_careless[seq_len(n), 1:44])
  storage.mode(resp) <- "double"
  resp
}

spec_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
             reverse_keyed = grepl("_R$", nm), max = 5L,
             stringsAsFactors = FALSE)
}

# ---- the registry describes what the code does ------------------------------

test_that("the registry validates, and its schema matches the resolver table", {
  specs <- cier_cutoff_specs()
  expect_s3_class(specs, "data.frame")
  expect_identical(nrow(specs), 19L)
  expect_identical(specs$method, cier_cutoff_methods())
  # Exactly the calibration-input selector has no value-only resolver: a resolver on a
  # selector that needs the response block would run on the wrong inputs, and a selector
  # without one is unreachable from resolve_cutoff().
  has_resolver <- !vapply(.cier_cutoff_resolvers, is.null, logical(1L))
  expect_identical(unname(has_resolver), specs$input != "calibration")
  expect_identical(names(.cier_cutoff_resolvers), specs$method)
})

test_that("every registry provenance label is one print / summary can render", {
  # cutoff_descriptor() aborts on an unknown label by design, so a selector whose
  # provenance is not in the display vocabulary would break print() the first time it
  # resolved anything.
  for (label in cier_cutoff_specs()$provenance) {
    expect_true(label %in% cier_index_cutoff_provenance(), info = label)
    expect_no_error(cutoff_descriptor(label, 0.05, "upper"))
  }
})

test_that("print's headline stays exhaustive over the registry", {
  # Same convention as cutoff_descriptor(): the switch aborts on an unknown label rather
  # than printing nothing, so a selector added without a headline fails loudly.
  for (m in cier_cutoff_specs()$method) {
    expect_true(nzchar(cutoff_spec_headline(m)), info = m)
  }
  expect_error(cutoff_spec_headline("nope"), class = "cier_error_state")
})

test_that("a malformed registry row is a typed state error", {
  bad <- cier_cutoff_specs()
  bad$input[[1L]] <- "telepathy"
  expect_error(validate_cier_cutoff_specs(bad), class = "cier_error_state")
  bad2 <- cier_cutoff_specs()[, -1L, drop = FALSE]
  expect_error(validate_cier_cutoff_specs(bad2), class = "cier_error_state")
  bad3 <- cier_cutoff_specs()
  bad3$abstains[[1L]] <- "gave_up"
  expect_error(validate_cier_cutoff_specs(bad3), class = "cier_error_state")
})

test_that("each selector's declared abstention statuses are the ones it emits", {
  # The `abstains` column is a claim about the resolvers; without this it is a comment.
  # One exception, by design: `insufficient_support_resolution` is raised where an index
  # meets a selector rather than inside any resolver, so it is declared here and EMITTED
  # in test-eligibility.R -- which walks every cell rather than the one call per status
  # below.
  status_of <- function(expr) {
    w <- tryCatch(expr, cier_warning_insufficient_items = function(w) w)
    cier_condition_data(w)$status
  }
  declared <- function(method) {
    row <- cier_cutoff_specs()[cier_cutoff_specs()$method == method, ]
    strsplit(row$abstains, ";", fixed = TRUE)[[1L]]
  }
  expect_identical(status_of(resolve_cutoff(as.numeric(1:5), "upper",
                                            share = 0.05)),
                   "too_few_scores")
  expect_identical(status_of(resolve_cutoff(rep(7, 25L), "upper", share = 0.05)),
                   "constant_scores")
  expect_setequal(declared("percentile"), c("too_few_scores", "constant_scores"))
  expect_identical(status_of(resolve_chord_cutoff(c(0.4, 0.9))), "too_few_scores")
  expect_identical(status_of(resolve_chord_cutoff(rep(0.42, 50L))),
                   "constant_scores")
  expect_identical(status_of(resolve_chord_cutoff(rep(c(1, 2), each = 25L),
                                                  "unique")),
                   "too_few_grid_points")
  expect_setequal(declared("chord"),
                  c("too_few_scores", "constant_scores", "too_few_grid_points",
                    "insufficient_support_resolution"))
  expect_identical(status_of(resolve_kneedle_cutoff(c(0.4, 0.9, 1.2))),
                   "too_few_scores")
  expect_identical(status_of(resolve_kneedle_cutoff(rep(0.42, 50L))),
                   "constant_scores")
  expect_identical(status_of(resolve_kneedle_cutoff(rep(c(1, 2, 3), each = 20L),
                                                    grid = "unique")),
                   "too_few_grid_points")
  expect_identical(status_of(resolve_kneedle_cutoff(as.numeric(1:50))), "no_knee")
  expect_setequal(declared("kneedle"),
                  c("too_few_scores", "constant_scores", "too_few_grid_points",
                    "no_knee",
                    "insufficient_support_resolution"))
  expect_identical(status_of(resolve_mad_cutoff(c(4))), "too_few_scores")
  expect_identical(status_of(resolve_mad_cutoff(c(rep(3, 30L), 1, 2, 9, 10))),
                   "zero_scale")
  expect_setequal(declared("mad"), c("too_few_scores", "zero_scale"))
  # mixture is pure base R, so it is checked BEFORE the engine skip below -- a skip placed
  # above it would silently drop five statuses on a machine without robustbase.
  set.seed(23L)
  expect_identical(status_of(resolve_mixture_cutoff(as.numeric(1:9))),
                   "too_few_scores")
  expect_identical(status_of(resolve_mixture_cutoff(rep(3, 40L))), "constant_scores")
  expect_identical(
    status_of(resolve_mixture_cutoff(c(rep(2, 900L), 1, 3, 4, 5, 6, 7, 8, 9, 10, 11),
                                     max_n = 50L, seed = 1L)),
    "constant_subsample"
  )
  expect_identical(
    status_of(resolve_mixture_cutoff(c(stats::rnorm(200L), stats::rnorm(60L, 5)),
                                     max_iter = 2L)),
    "not_converged"
  )
  # Bounded: an unbounded search would hang the suite rather than fail it if the RNG
  # stream ever shifted so that no draw reaches the state.
  bulk <- NULL
  for (i in seq_len(50L)) {
    candidate <- stats::rnorm(600L)
    if (identical(mixture_crossover(candidate)$status, "no_crossover")) {
      bulk <- candidate
      break
    }
  }
  expect_false(is.null(bulk))
  expect_identical(status_of(resolve_mixture_cutoff(bulk)), "no_crossover")
  expect_setequal(declared("mixture"),
                  c("too_few_scores", "constant_scores", "constant_subsample",
                    "not_converged", "no_crossover",
                    "insufficient_support_resolution"))
  expect_identical(status_of(resolve_conformal_cutoff(as.numeric(1:20), "upper",
                                                      0.05, numeric(0))),
                   "no_calibration")
  expect_setequal(declared("conformal"), "no_calibration")
  expect_identical(status_of(resolve_triangle_cutoff(as.numeric(1:7))),
                   "too_few_scores")
  expect_identical(status_of(resolve_triangle_cutoff(rep(3, 40L))), "constant_scores")
  expect_identical(status_of(resolve_triangle_cutoff(rep(c(1, 2, 3), each = 20L),
                                                     grid = "unique")),
                   "too_few_grid_points")
  expect_identical(status_of(resolve_triangle_cutoff(c(1, 2, 3, rep(10, 30L)))),
                   "no_tail")
  expect_setequal(declared("triangle"),
                  c("too_few_scores", "constant_scores", "too_few_grid_points",
                    "no_tail",
                    "insufficient_support_resolution"))
  expect_identical(status_of(resolve_otsu_cutoff(c(4))), "too_few_scores")
  expect_identical(status_of(resolve_otsu_cutoff(rep(7, 40L))), "constant_scores")
  expect_identical(status_of(resolve_otsu_cutoff(c(rep(-1e200, 10L), rep(1e200, 10L)))),
                   "non_finite_variance")
  expect_setequal(declared("otsu"),
                  c("too_few_scores", "constant_scores", "non_finite_variance",
                    "insufficient_support_resolution"))
  expect_identical(status_of(resolve_max_gap_cutoff(c(1, 2, 3))), "too_few_scores")
  expect_identical(status_of(resolve_max_gap_cutoff(rep(3, 40L))), "constant_scores")
  expect_identical(status_of(resolve_max_gap_cutoff(rep(c(1, 2, 3), each = 20L),
                                                    grid = "unique")),
                   "too_few_grid_points")
  expect_identical(status_of(resolve_max_gap_cutoff(c(rep(5, 20L), 1, 2, 3, 4))),
                   "no_gap")
  expect_identical(status_of(resolve_max_gap_cutoff(as.numeric(1:10))), "tied_gap")
  expect_setequal(declared("max_gap"),
                  c("too_few_scores", "constant_scores", "too_few_grid_points",
                    "no_gap", "tied_gap",
                    "insufficient_support_resolution"))
  expect_identical(status_of(resolve_gesd_cutoff(as.numeric(1:14))), "too_few_scores")
  expect_identical(status_of(resolve_gesd_cutoff(rep(3, 40L))), "constant_scores")
  set.seed(2L)
  expect_identical(status_of(resolve_gesd_cutoff(stats::rnorm(200L))), "no_outlier")
  expect_setequal(declared("gesd"),
                  c("too_few_scores", "constant_scores", "no_outlier",
                    "insufficient_support_resolution"))
  expect_identical(status_of(resolve_median_cutoff(rep(NA_real_, 5L), 0.5)),
                   "no_finite_values")
  expect_identical(status_of(resolve_median_cutoff(c(-1, -0.5, -0.2), 0.5)),
                   "nonpositive_median")
  expect_setequal(declared("median_relative"),
                  c("no_finite_values", "nonpositive_median"))
  # The person-fit null's four causes, through the two wrappers that own it.
  items <- spec_items()
  flat_items <- data.frame(max = 5L)[rep(1L, 12L), , drop = FALSE]
  flat <- matrix(3, nrow = 40L, ncol = 12L)
  mc <- suppressMessages(c(
    status_of(cier_gnormed(spec_matrix(1L), items, seed = 1)),
    status_of(cier_gnormed(spec_matrix(5L)[, 1:2, drop = FALSE],
                           items[1:2, , drop = FALSE], seed = 1)),
    status_of(cier_ht(flat, flat_items, method = "mc_null", seed = 1)),
    status_of(cier_ht(spec_matrix(5L)[, 1, drop = FALSE],
                      items[1, , drop = FALSE], method = "mc_null", seed = 1))
  ))
  expect_true(all(mc %in% declared("mc_null")), info = paste(mc, collapse = ", "))
  # The engine-backed selectors go LAST -- a skip placed earlier would take every selector
  # below it down with it on a machine without that engine. `engine_unavailable` is
  # exercised for all four together in test-cutoff-engines-absent.R.
  absent <- function(expr) {
    local_mocked_bindings(has_engine = function(pkg) FALSE)
    status_of(expr)
  }
  skip_if_not_installed("robustbase")
  expect_identical(status_of(resolve_adjbox_cutoff(as.numeric(1:4))),
                   "too_few_scores")
  expect_identical(status_of(resolve_adjbox_cutoff(rep(3, 20L))), "constant_scores")
  expect_identical(status_of(resolve_adjbox_cutoff(c(1, 2, rep(5, 30L), 8, 9))),
                   "zero_scale")
  expect_identical(absent(resolve_adjbox_cutoff(as.numeric(1:20))),
                   "engine_unavailable")
  expect_setequal(declared("adjbox"),
                  c("too_few_scores", "constant_scores", "zero_scale",
                    "engine_unavailable"))
  set.seed(31L)
  skip_if_not_installed("evd")
  expect_identical(status_of(resolve_gpd_cutoff(stats::rnorm(20L))), "too_few_scores")
  expect_identical(status_of(resolve_gpd_cutoff(rep(3, 200L))), "constant_scores")
  expect_identical(
    status_of(resolve_gpd_cutoff(c(rep(0, 60L), rep(1, 100L), 2:11))),
    "too_few_exceedances"
  )
  expect_identical(status_of(resolve_gpd_cutoff(stats::rnorm(500L), share = 0.15)),
                   "share_above_threshold")
  expect_identical(
    local({
      local_mocked_bindings(fpot = function(...) stop("no"), .package = "evd")
      status_of(resolve_gpd_cutoff(stats::rexp(300L)))
    }),
    "fit_failed"
  )
  expect_identical(absent(resolve_gpd_cutoff(stats::rexp(300L))), "engine_unavailable")
  expect_setequal(declared("gpd"),
                  c("too_few_scores", "constant_scores", "too_few_exceedances",
                    "share_above_threshold", "fit_failed", "engine_unavailable",
                    "insufficient_support_resolution"))
  skip_if_not_installed("changepoint")
  expect_identical(status_of(resolve_pelt_cutoff(as.numeric(1:9))), "too_few_scores")
  expect_identical(status_of(resolve_pelt_cutoff(rep(3, 40L))), "constant_scores")
  expect_identical(status_of(resolve_pelt_cutoff(rep(c(1, 2, 3), each = 20L),
                                                 grid = "unique")),
                   "too_few_grid_points")
  expect_identical(status_of(resolve_pelt_cutoff(c(rep(-1e200, 10L), rep(1e200, 10L)))),
                   "non_finite_variance")
  expect_identical(status_of(resolve_pelt_cutoff(as.numeric(1:12))),
                   "no_changepoint")
  expect_identical(absent(resolve_pelt_cutoff(stats::rnorm(300L))),
                   "engine_unavailable")
  expect_setequal(declared("pelt"),
                  c("too_few_scores", "constant_scores", "too_few_grid_points",
                    "non_finite_variance", "no_changepoint", "engine_unavailable",
                    "insufficient_support_resolution"))
  skip_if_not_installed("locfdr")
  expect_identical(status_of(resolve_locfdr_cutoff(stats::rnorm(199L))),
                   "too_few_scores")
  expect_identical(status_of(resolve_locfdr_cutoff(rep(3, 400L))), "constant_scores")
  expect_identical(
    status_of(resolve_locfdr_cutoff(c(rep(5, 300L), stats::rnorm(150L, 20)))),
    "zero_scale"
  )
  expect_identical(
    status_of(resolve_locfdr_cutoff(stats::qnorm(stats::ppoints(600L)))),
    "no_separation"
  )
  expect_identical(
    local({
      local_mocked_bindings(locfdr = function(...) stop("no"), .package = "locfdr")
      status_of(resolve_locfdr_cutoff(c(stats::rnorm(400L), stats::rnorm(60L, 4))))
    }),
    "fit_failed"
  )
  expect_identical(absent(resolve_locfdr_cutoff(stats::rnorm(400L))),
                   "engine_unavailable")
  expect_setequal(declared("locfdr"),
                  c("too_few_scores", "constant_scores", "zero_scale", "fit_failed",
                    "no_separation", "engine_unavailable",
                    "insufficient_support_resolution"))
})

# ---- cier_cutoff(): construction and validation -----------------------------

test_that("cier_cutoff builds a spec carrying the registry's default level", {
  s <- cier_cutoff("percentile")
  expect_s3_class(s, "cier_cutoff_spec")
  expect_identical(s$method, "percentile")
  expect_identical(s$rate, 0.05)
  expect_identical(s$rate_arg, "share")
  expect_identical(s$tie, NA_character_)
  expect_identical(cier_cutoff("chisq")$rate, 0.001)
  expect_identical(cier_cutoff("mc_null")$rate, 0.05)
  expect_identical(cier_cutoff("median_relative")$rate, 0.5)
  # A rule that reads the shape of the scores carries no level at all.
  expect_true(is.na(cier_cutoff("chord")$rate))
})

test_that("a level under the wrong name is a typed error, never a silent rename", {
  # The rule the package's whole vocabulary rests on: `share` is a review budget,
  # `alpha` a calibrated level. Accepting either name for either quantity would
  # re-assert exactly what the documentation denies.
  expect_error(cier_cutoff("percentile", alpha = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("chisq", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("mc_null", share = 0.05), class = "cier_error_input")
  expect_error(cier_cutoff("median_relative", share = 0.5), class = "cier_error_input")
  expect_error(cier_cutoff("chord", share = 0.05), class = "cier_error_input")
  err <- expect_error(cier_cutoff("percentile", frac = 0.5),
                      class = "cier_error_input")
  expect_identical(cier_condition_data(err)$observed, "frac")
})

test_that("a level outside its own range is rejected on the selector's own scale", {
  expect_error(cier_cutoff("percentile", share = 1.5), class = "cier_error_input")
  expect_error(cier_cutoff("percentile", share = 0), class = "cier_error_input")
  expect_error(cier_cutoff("chisq", alpha = 1), class = "cier_error_input")
  # `frac` is a multiplier in (0, 1], so 1 is legal where 1 is not legal for a share.
  expect_identical(cier_cutoff("median_relative", frac = 1)$rate, 1)
  expect_error(cier_cutoff("median_relative", frac = 2), class = "cier_error_input")
})

test_that("an unsupported knob is a typed error rather than a silent no-op", {
  # A knob quietly ignored leaves the selector running on its default while the call
  # says otherwise -- the failure mode the spec exists to prevent.
  expect_error(cier_cutoff("percentile", grid = "unique"), class = "cier_error_input")
  expect_error(cier_cutoff("percentile", n_grid = 500L), class = "cier_error_input")
  expect_error(cier_cutoff("percentile", S = 1), class = "cier_error_input")
  expect_error(cier_cutoff("percentile", tie = "loose"), class = "cier_error_input")
  # `gate` is not a knob a selector declares -- every value-resolvable one is gateable --
  # so it is refused only where the METHOD bars it (conformal) or has no score shape for
  # a gate to read (the index-bound pair). `FALSE` is ungated and is always accepted.
  expect_false(cier_cutoff("percentile", gate = FALSE)$gate)
  expect_s3_class(cier_cutoff("percentile", gate = TRUE)$gate, "cier_gate_spec")
  expect_error(cier_cutoff("percentile", gate = "yes"), class = "cier_error_input")
  expect_error(cier_cutoff("chisq", gate = TRUE), class = "cier_error_input")
  expect_error(cier_cutoff("conformal", calib = 1:50, gate = TRUE),
               class = "cier_error_input")
})

test_that("a curve rule always carries a declared grid, defaulted when unset", {
  # The point of the column: a selector that reads the shape of a curve is
  # under-specified without saying which curve, so the spec never leaves it blank.
  s <- cier_cutoff("chord")
  expect_identical(s$grid, "all")
  expect_identical(s$n_grid, NA_integer_)     # nothing to thin
  expect_identical(cier_cutoff("chord", grid = "unique")$grid, "unique")
  thin <- cier_cutoff("chord", grid = "thin")
  expect_identical(thin$n_grid, 2000L)        # the declared default
  expect_identical(cier_cutoff("chord", grid = "thin", n_grid = 500L)$n_grid, 500L)
  expect_error(cier_cutoff("chord", grid = "coarse"), class = "cier_error_input")
  # `n_grid` sizes the thinning and nothing else; silently ignoring it elsewhere would
  # leave the call saying one thing and the resolver doing another.
  err <- expect_error(cier_cutoff("chord", n_grid = 500L), class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "n_grid")
  expect_error(cier_cutoff("chord", grid = "unique", n_grid = 500L),
               class = "cier_error_input")
  # Two points cannot bend, so they are not a grid a curve rule can be asked for.
  expect_error(cier_cutoff("chord", grid = "thin", n_grid = 2L),
               class = "cier_error_input")
  expect_error(cier_cutoff("chord", grid = "thin", n_grid = 10.5),
               class = "cier_error_input")
})

test_that("cier_cutoff refuses a method that is already an argument, or unknown", {
  # `fixed` and `literal` are real resolution paths, but a spec form would be a second
  # spelling of `frac` / `cutoff = <number>`.
  expect_error(cier_cutoff("fixed"), class = "cier_error_input")
  expect_error(cier_cutoff("literal"), class = "cier_error_input")
  expect_error(cier_cutoff("nope"), class = "cier_error_input")
  expect_error(cier_cutoff(1), class = "cier_error_input")
})

test_that("print names the method, what the level means, and the tie rule", {
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    p <- paste(capture.output(print(cier_cutoff("percentile", share = 0.10))),
               collapse = " ")
    q <- paste(capture.output(print(cier_cutoff("mc_null", tie = "strict"))),
               collapse = " ")
    r <- paste(capture.output(print(cier_cutoff("chord"))), collapse = " ")
  })
  expect_match(p, "Method: percentile", fixed = TRUE)
  expect_match(p, "share = 0.1", fixed = TRUE)
  expect_match(p, "review budget", fixed = TRUE)
  expect_match(p, "inclusive (the index default)", fixed = TRUE)
  expect_match(q, "alpha = 0.05", fixed = TRUE)
  expect_match(q, "calibrated level", fixed = TRUE)
  expect_match(q, "Ties at the cutoff: strict", fixed = TRUE)
  expect_match(q, "Draws random numbers", fixed = TRUE)
  # A rate-free rule must not print a level it does not have.
  expect_match(r, "Level: none", fixed = TRUE)
  expect_match(r, "upper-tail indices only", fixed = TRUE)
})

test_that("print reports the hyperparameters the caller set, and only those", {
  # A spec carrying a knob that moves the cutoff must not print as if it were on the
  # selector's default -- and it does not carry the defaults, so it must not invent them.
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    set <- paste(capture.output(print(cier_cutoff("kneedle", S = 2,
                                                  curve = "concave"))),
                 collapse = " ")
    unset <- paste(capture.output(print(cier_cutoff("kneedle"))), collapse = " ")
    fence <- paste(capture.output(print(cier_cutoff("mad", z = 3))), collapse = " ")
  })
  expect_match(set, "Set: S = 2, curve = concave.", fixed = TRUE)
  expect_false(grepl("Set:", unset, fixed = TRUE))
  expect_match(fence, "Set: z = 3.", fixed = TRUE)
  # An explicit NULL asks for the selector's own default, so it is not a setting to
  # report -- it is dropped rather than printed as `spar = NULL`.
  expect_identical(cier_cutoff("kneedle", spar = NULL)$params, list())
  # Neither takes a level, so neither may print one.
  expect_match(unset, "Level: none", fixed = TRUE)
  expect_match(fence, "Level: none", fixed = TRUE)
})

test_that("print says which curve a grid-supporting rule will walk", {
  withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
    a <- paste(capture.output(print(cier_cutoff("chord"))), collapse = " ")
    u <- paste(capture.output(print(cier_cutoff("chord", grid = "unique"))),
               collapse = " ")
    t <- paste(capture.output(print(cier_cutoff("chord", grid = "thin",
                                                n_grid = 500L))), collapse = " ")
    p <- paste(capture.output(print(cier_cutoff("percentile"))), collapse = " ")
  })
  expect_match(a, "Grid: all -- walks every finite score.", fixed = TRUE)
  expect_match(u, "Grid: unique -- walks the distinct scores.", fixed = TRUE)
  # "up to": the spec has met no data, so the realised count can be smaller.
  expect_match(t, "Grid: thin -- walks up to 500 evenly spaced ranks.", fixed = TRUE)
  # A rule that walks no curve must not print a grid it does not have.
  expect_false(grepl("Grid:", p, fixed = TRUE))
  # Same fail-loudly convention as the headline switch beside it.
  bad <- cier_cutoff("chord")
  bad$grid <- "coarse"
  expect_error(cutoff_spec_grid_line(bad), class = "cier_error_state")
})

# ---- a spec re-expresses the existing rules, cutoff for cutoff --------------

test_that("a spec reaches the same cutoff as the argument spelling the same rule", {
  resp <- spec_matrix()
  items <- spec_items()
  secs <- c(420, 412, 505, 388, 470, 401, 440, 415, 380, 460,
            405, 390, 430, 365, 480, 445, 398, 455, 425, 372, 95, 47, 88, 110)
  pairs <- list(
    list(id = "percentile",
         a = function() cier_irv(resp, share = 0.10),
         b = function() {
           cier_irv(resp, cutoff = cier_cutoff("percentile", share = 0.10))
         }),
    list(id = "chord",
         a = function() cier_lazr(resp, cutoff_method = "chord"),
         b = function() cier_lazr(resp, cutoff = cier_cutoff("chord"))),
    list(id = "chisq",
         a = function() cier_mahalanobis(resp, alpha = 0.01),
         b = function() {
           cier_mahalanobis(resp, cutoff = cier_cutoff("chisq", alpha = 0.01))
         }),
    list(id = "mc_null_gnormed",
         a = function() cier_gnormed(resp, items, alpha = 0.02, seed = 7),
         b = function() {
           cier_gnormed(resp, items, seed = 7,
                        cutoff = cier_cutoff("mc_null", alpha = 0.02))
         }),
    list(id = "mc_null_ht",
         a = function() cier_ht(resp, items, method = "mc_null", seed = 7),
         b = function() {
           cier_ht(resp, items, seed = 7, cutoff = cier_cutoff("mc_null"))
         }),
    list(id = "median_relative",
         a = function() cier_total_time(secs, frac_median = 0.4),
         b = function() {
           cier_total_time(secs, cutoff = cier_cutoff("median_relative",
                                                      frac = 0.4))
         })
  )
  for (p in pairs) {
    a <- suppressWarnings(p$a())
    b <- suppressWarnings(p$b())
    expect_identical(b$cutoff, a$cutoff, info = paste(p$id, "cutoff"))
    expect_identical(b$flagged, a$flagged, info = paste(p$id, "flagged"))
    # ... and records the same provenance, so print() cannot tell the two apart either.
    expect_identical(b$cutoff_method, a$cutoff_method, info = paste(p$id, "method"))
    expect_identical(b$cutoff_rate, a$cutoff_rate, info = paste(p$id, "rate"))
  }
})

test_that("a value-based spec cuts an index whose own default is a different rule", {
  # The capability the spec adds: longstring cuts at a fraction of the item count and
  # Gnormed at a simulated null, but both can be put on a percentile budget.
  resp <- spec_matrix()
  items <- spec_items()
  ls <- cier_longstring(resp, cutoff = cier_cutoff("percentile", share = 0.10))
  expect_identical(ls$cutoff_method, "percentile")
  expect_identical(ls$cutoff_rate, 0.10)
  expect_identical(ls$cutoff,
                   resolve_cutoff(ls$value, "upper", share = 0.10))
  gn <- cier_gnormed(resp, items, cutoff = cier_cutoff("percentile", share = 0.10))
  expect_identical(gn$cutoff_method, "percentile")
  # And it does so without building the Monte-Carlo null: a percentile cutoff draws no
  # random numbers, so it cannot depend on the stream.
  set.seed(3)
  g1 <- cier_gnormed(resp, items, cutoff = cier_cutoff("percentile"))
  set.seed(99)
  expect_identical(g1, cier_gnormed(resp, items, cutoff = cier_cutoff("percentile")))
})

test_that("a spec's tie rule reaches the flags and is recorded", {
  resp <- spec_matrix()
  strict <- suppressWarnings(
    cier_even_odd(resp, spec_items(),
                  cutoff = cier_cutoff("percentile", tie = "strict"))
  )
  loose <- suppressWarnings(cier_even_odd(resp, spec_items()))
  expect_identical(strict$tie, "strict")
  expect_identical(loose$tie, "inclusive")
  # Even-odd's Spearman-Brown clamp puts a tie mass at +1, so the comparator moves real
  # respondents rather than being a no-op on this fixture.
  expect_identical(strict$cutoff, loose$cutoff)
  expect_lt(sum(strict$flagged, na.rm = TRUE), sum(loose$flagged, na.rm = TRUE))
})

# ---- grid x tie: the two knobs that change the answer without changing the rule ----
# Both are recorded on the index rather than left to the call site, because both move the
# flag set on their own: the grid decides which curve a knee is read off (chord ranges
# 5.85%-13.5% on one public sample by grid choice alone), the comparator decides which
# side of the cut a tie mass falls on. The matrix runs every selector declaring
# `supports_grid`, so a curve selector added without provenance fails here.

test_that("every grid-supporting selector records grid x tie in its provenance", {
  resp <- spec_matrix(200L)
  specs <- cier_cutoff_specs()
  curve_methods <- specs$method[specs$supports_grid & specs$user_selectable]
  # Extend the fixture, not the loop: a curve selector added without provenance fails.
  expect_identical(curve_methods, c("chord", "kneedle", "triangle", "max_gap", "pelt"))
  skip_if_not_installed("changepoint")
  # An upper-tail index for the upper-tail curve rules; Laz.R's scores are continuous
  # enough for the three grids to differ and repeat enough to put a mass on the cut.
  grids <- list(list(grid = "all"), list(grid = "unique"),
                list(grid = "thin", n_grid = 25L))
  seen <- 0L
  for (m in curve_methods) {
    for (g in grids) {
      for (tie in cier_flag_ties()) {
        spec <- do.call(cier_cutoff, c(list(m), g, list(tie = tie)))
        out <- suppressWarnings(cier_lazr(resp, cutoff = spec))
        info <- paste(m, g$grid, tie)
        expect_identical(out$grid, g$grid, info = info)
        expect_identical(out$tie, tie, info = info)
        # The REALISED count, not the request: thinning past the data keeps the data.
        expect_true(out$n_grid <= sum(is.finite(out$value)), info = info)
        expect_gte(out$n_grid, 3L)
        expect_identical(out$cutoff_method, m, info = info)
        # The comparator that produced the flags is the one recorded beside them.
        expect_identical(out$flagged,
                         apply_flag(out$value, out$cutoff, out$direction, tie),
                         info = info)
        seen <- seen + 1L
      }
    }
  }
  expect_identical(seen, length(curve_methods) * length(grids) * 2L)
})

test_that("the grid and the comparator each move the flag set on their own", {
  # Neither is cosmetic: holding the tie rule fixed, the grid changes the cutoff; holding
  # the grid fixed, the comparator changes the flags at an unchanged cutoff.
  resp <- spec_matrix(200L)
  by_grid <- lapply(c("all", "unique"), function(g) {
    suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("chord", grid = g)))
  })
  expect_false(identical(by_grid[[1L]]$cutoff, by_grid[[2L]]$cutoff))
  loose <- suppressWarnings(cier_lazr(resp, cutoff = cier_cutoff("chord")))
  strict <- suppressWarnings(
    cier_lazr(resp, cutoff = cier_cutoff("chord", tie = "strict"))
  )
  expect_identical(strict$cutoff, loose$cutoff)
  expect_lt(sum(strict$flagged, na.rm = TRUE), sum(loose$flagged, na.rm = TRUE))
  # ... and the difference is exactly the tie mass the index reports.
  expect_identical(sum(loose$flagged, na.rm = TRUE) - sum(strict$flagged, na.rm = TRUE),
                   sum(index_boundary(loose), na.rm = TRUE))
})

test_that("a selector that walks no curve leaves the realised grid empty", {
  # The grid pair is a record of what happened, not a slot everything fills in: an index
  # cut at a percentile or a chi-square tail walked no curve and says so.
  resp <- spec_matrix(60L)
  for (out in list(suppressWarnings(cier_irv(resp)),
                   suppressWarnings(cier_mahalanobis(resp)),
                   cier_longstring(resp),
                   cier_irv(resp, cutoff = "none"))) {
    expect_identical(out$grid, NA_character_, info = out$method)
    expect_identical(out$n_grid, NA_integer_, info = out$method)
  }
})

test_that("an abstaining curve selector records no realised grid", {
  # Nothing was walked, so there is no grid to report -- but the strategy it TRIED is
  # still in cutoff_method, which is what keeps it out of score-only mode.
  flat <- matrix(3, nrow = 40L, ncol = 12L)
  out <- suppressWarnings(cier_lazr(flat, cutoff = cier_cutoff("chord",
                                                               grid = "unique")))
  expect_identical(out$cutoff, NA_real_)
  expect_identical(out$cutoff_method, "chord")
  expect_identical(out$grid, NA_character_)
  expect_identical(out$n_grid, NA_integer_)
  expect_false(is_score_only(out))
})

# ---- which selectors an index accepts ---------------------------------------

test_that("a spec for the wrong tail or the wrong index is a typed error", {
  resp <- spec_matrix()
  items <- spec_items()
  # chord cuts an upper tail; IRV flags the lower one.
  err <- expect_error(cier_irv(resp, cutoff = cier_cutoff("chord")),
                      class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "cutoff")
  expect_identical(cier_condition_data(err)$observed, "chord")
  # median_relative cuts a lower tail; longstring flags the upper one.
  expect_error(cier_longstring(resp, cutoff = cier_cutoff("median_relative")),
               class = "cier_error_input")
  # An index-bound rule cannot be borrowed by an index that cannot supply its input.
  expect_error(cier_mahalanobis(resp, cutoff = cier_cutoff("mc_null")),
               class = "cier_error_input")
  expect_error(cier_gnormed(resp, items, cutoff = cier_cutoff("chisq")),
               class = "cier_error_input")
})

test_that("an index-bound selector without its resolver is a typed state error", {
  # Every index that accepts an index-bound selector today supplies the bridge, so this
  # guards the next one: without it, resolve_cutoff() would run chisq with no `df` and
  # fail untyped inside qchisq() rather than naming the missing wiring.
  spec <- cier_cutoff("chisq", alpha = 0.01)
  row <- cier_method_spec("cier_mahalanobis")
  expect_error(spec_cutoff(spec, c(1, 2, 3), row, bridges = list()),
               class = "cier_error_state")
  # With the bridge the same call resolves, so the guard is about the wiring and not
  # about chisq being unusable here.
  ok <- spec_cutoff(spec, c(1, 2, 3), row,
                    bridges = list(chisq = function(rate) {
                      resolve_cutoff(method = "chisq", df = 44, alpha = rate)
                    }))
  expect_identical(ok$cutoff, as.numeric(stats::qchisq(0.99, df = 44)))
  expect_identical(ok$provenance$method, "chisq")
})

test_that("index_cutoff_methods lists exactly the specs an index accepts", {
  # The list the error messages promise, checked against what the wrappers do.
  for (m in cier_method_specs()$method) {
    row <- cier_method_spec(m)
    usable <- index_cutoff_methods(row)
    expect_true("percentile" %in% usable, info = m)
    # Every listed method builds a spec, and no listed method cuts the wrong tail.
    for (u in usable) {
      spec_row <- cier_cutoff_spec_row(u, user_only = TRUE)
      expect_true(is.na(spec_row$direction) ||
                    identical(spec_row$direction, row$flag_direction),
                  info = paste(m, u))
    }
  }
  # Ht's opt-in mc_null is the one index-bound selector an index does not default to.
  expect_true("mc_null" %in% index_cutoff_methods(cier_method_spec("cier_ht")))
  expect_false("mc_null" %in%
                 index_cutoff_methods(cier_method_spec("cier_person_total")))
})

# ---- cier_screen: one rule across the battery -------------------------------

test_that("a battery-wide spec puts every index on the same rule", {
  resp <- spec_matrix()
  items <- spec_items()
  sc <- suppressWarnings(
    cier_screen(resp, items, seed = 1,
                cutoff = cier_cutoff("percentile", share = 0.10))
  )
  methods <- vapply(sc$indices, function(ix) ix$cutoff_method, character(1L))
  rates <- vapply(sc$indices, function(ix) ix$cutoff_rate, numeric(1L))
  expect_true(all(methods == "percentile"))
  expect_true(all(rates == 0.10))
  # `share` alone leaves the non-percentile indices on their own rule, which is the
  # difference the spec form makes.
  sc2 <- suppressWarnings(cier_screen(resp, items, seed = 1, share = 0.10))
  expect_identical(sc2$indices$cier_mahalanobis$cutoff_method, "chisq")
  expect_identical(sc2$indices$cier_longstring$cutoff_method, "fixed_fraction")
})

test_that("cier_screen refuses a battery-wide spec some member cannot honour", {
  resp <- spec_matrix()
  items <- spec_items()
  # Raised before any index runs, so the caller is not told after nine have been scored.
  err <- expect_error(cier_screen(resp, items, cutoff = cier_cutoff("chord")),
                      class = "cier_error_input")
  bad <- cier_condition_data(err)$observed
  expect_true("cier_irv" %in% bad)
  expect_false("cier_longstring" %in% bad)
  # Narrowing the battery to the tail the rule cuts makes the same call legal.
  expect_no_error(suppressWarnings(
    cier_screen(resp, items, methods = c("cier_longstring", "cier_even_odd"),
                cutoff = cier_cutoff("chord"))
  ))
})

test_that("cier_screen still refuses a bare number, and the score-only sentinel works", {
  resp <- spec_matrix()
  items <- spec_items()
  err <- expect_error(cier_screen(resp, items, cutoff = 3),
                      class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "cutoff")
  expect_error(cier_screen(resp, items, cutoff = "auto"), class = "cier_error_input")
  # A battery-wide spec is a cutoff, so it clashes with `share` and with a per-index
  # cutoff knob exactly as `"none"` does.
  expect_error(cier_screen(resp, items, share = 0.1,
                           cutoff = cier_cutoff("percentile")),
               class = "cier_error_input")
  expect_error(cier_screen(resp, items, cutoff = cier_cutoff("percentile"),
                           control = list(cier_irv = list(share = 0.2))),
               class = "cier_error_input")
})

test_that("cier_screen's tie block names the side the comparator actually puts them on", {
  # The block's whole job is to say which way a tie mass fell, so the strict branch has to
  # be pinned too -- inverted, it would tell every strict-comparator user that the
  # respondents it EXCLUDED were flagged.
  resp <- as.matrix(bfi_careless[, 1:44])
  storage.mode(resp) <- "double"
  items <- spec_items()
  lines <- function(tie) {
    sc <- suppressWarnings(
      cier_screen(resp, items, methods = "cier_longstring",
                  cutoff = cier_cutoff("percentile", share = 0.025, tie = tie))
    )
    withr::with_options(list(cli.width = 200, cli.unicode = FALSE), {
      paste(capture.output(print(sc)), collapse = " ")
    })
  }
  expect_match(lines("inclusive"),
               "cier_longstring            18 / 394 sit exactly at 44 (flagged)",
               fixed = TRUE)
  expect_match(lines("strict"),
               "cier_longstring            18 / 394 sit exactly at 44 (not flagged)",
               fixed = TRUE)
})

test_that("a per-index grid clashes with a battery-wide cutoff, before anything runs", {
  # `grid` sets no cutoff, but it decides where a curve rule's cutoff lands -- and a
  # battery-wide spec carries its own. Honouring both is not a thing the call can mean, so
  # it is refused up front rather than reported by the tenth index after nine have scored.
  # The FULL sample, not the 120-row slice: longest string takes 15 distinct values on
  # that slice and 25 on the whole of bfi_careless, so only the whole of it clears
  # R-SUPPORT and lets chord resolve a grid to compare.
  resp <- spec_matrix(nrow(bfi_careless))
  items <- spec_items()
  upper <- c("cier_lazr", "cier_longstring")       # both upper tail, so chord is legal
  for (knob in list(list(grid = "unique"), list(n_grid = 100L))) {
    err <- expect_error(
      cier_screen(resp, items, methods = upper, cutoff = cier_cutoff("chord"),
                  control = list(cier_lazr = knob)),
      class = "cier_error_input"
    )
    expect_identical(cier_condition_data(err)$observed, names(knob))
    # Score-only mode resolves no cutoff at all, so a grid is just as contradictory there.
    expect_error(
      cier_screen(resp, items, methods = upper, cutoff = "none",
                  control = list(cier_lazr = knob)),
      class = "cier_error_input"
    )
  }
  # The battery-wide spec's own grid still reaches every member -- the clash is about two
  # answers, not about grids in a screen.
  sc <- suppressWarnings(
    cier_screen(resp, items, methods = upper,
                cutoff = cier_cutoff("chord", grid = "unique"))
  )
  expect_true(all(vapply(sc$indices, function(ix) ix$grid, character(1L)) == "unique"))
  # And a per-index grid is fine when nothing else is claiming the cutoff.
  sc2 <- suppressWarnings(
    cier_screen(resp, items, methods = upper,
                control = list(cier_lazr = list(cutoff_method = "chord",
                                                grid = "unique")))
  )
  expect_identical(sc2$indices$cier_lazr$grid, "unique")
  expect_identical(sc2$indices$cier_longstring$grid, NA_character_)
})

test_that("a null-referenced spec still supplies the agreement baseline's nominal", {
  # screen_null_rate() reads the strategy in force; a spec IS that strategy, so a
  # chi-square spec must not be reported as an uncalibrated percentile vote.
  chisq_spec <- cier_cutoff("chisq", alpha = 0.01)
  control <- list(cier_mahalanobis = list(cutoff = chisq_spec))
  groups <- c(cier_mahalanobis = "cier_mahalanobis")
  expect_identical(
    unname(screen_null_rate("cier_mahalanobis", groups, control)), 0.01
  )
  # A percentile spec is as tautological as the percentile default -> no nominal.
  control2 <- list(cier_mahalanobis = list(cutoff = cier_cutoff("percentile")))
  expect_identical(
    unname(screen_null_rate("cier_mahalanobis", groups, control2)), NA_real_
  )
})
