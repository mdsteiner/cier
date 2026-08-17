# The cutoff spec (cier_cutoff) and the selector registry (cier_cutoff_specs).
#
# Trust model: a spec must resolve to the SAME cutoff as naming the rule and its knobs
# the same rule -- that equivalence is what makes the spec a re-expression of the
# existing selectors rather than a second implementation of them. The registry's own
# columns are then checked against the code they describe (the resolver table, the
# provenance vocabulary, the abstention statuses the resolvers actually emit), so a row
# cannot claim a property nothing enforces.

# ---- the registry describes what the code does ------------------------------

test_that("the registry validates, and its schema matches the resolver table", {
  specs <- cier_cutoff_specs()
  expect_s3_class(specs, "data.frame")
  expect_identical(nrow(specs), 11L)
  expect_identical(specs$method, cier_cutoff_methods())
  # Exactly the calibration-input selector has no value-only resolver: a resolver on a
  # selector that needs the response block would run on the wrong inputs, and a selector
  # without one is unreachable from resolve_cutoff().
  has_resolver <- !vapply(.cier_cutoff_resolvers, is.null, logical(1L))
  expect_identical(unname(has_resolver), specs$input != "calibration")
  expect_identical(names(.cier_cutoff_resolvers), specs$method)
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
  # The boolean flag columns and the grid-point floor that hangs off one of them: a flag
  # that is not a non-missing logical, and a selector claiming a curve it declares no
  # floor for. Both paths are otherwise unreached by any test in the suite.
  bad4 <- cier_cutoff_specs()
  bad4$seeded[bad4$method == "mad"] <- NA
  expect_error(validate_cier_cutoff_specs(bad4), class = "cier_error_state")
  bad5 <- cier_cutoff_specs()
  bad5$supports_grid[bad5$method == "percentile"] <- TRUE
  expect_error(validate_cier_cutoff_specs(bad5), class = "cier_error_state")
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
  expect_error(cier_cutoff("chord", share = 0.05), class = "cier_error_input")
  err <- expect_error(cier_cutoff("percentile", frac = 0.5),
                      class = "cier_error_input")
  expect_identical(cier_condition_data(err)$observed, "frac")
})

test_that("a level outside its own range is rejected on the selector's own scale", {
  expect_error(cier_cutoff("percentile", share = 1.5), class = "cier_error_input")
  expect_error(cier_cutoff("percentile", share = 0), class = "cier_error_input")
  expect_error(cier_cutoff("chisq", alpha = 1), class = "cier_error_input")
})

test_that("an unsupported knob is a typed error rather than a silent no-op", {
  # A knob quietly ignored leaves the selector running on its default while the call
  # says otherwise -- the failure mode the spec exists to prevent.
  expect_error(cier_cutoff("percentile", grid = "unique"), class = "cier_error_input")
  expect_error(cier_cutoff("percentile", n_grid = 500L), class = "cier_error_input")
  expect_error(cier_cutoff("percentile", S = 1), class = "cier_error_input")
  expect_error(cier_cutoff("percentile", tie = "loose"), class = "cier_error_input")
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

test_that("cier_cutoff refuses an unknown method, and builds the conventional two", {
  expect_error(cier_cutoff("nope"), class = "cier_error_input")
  expect_error(cier_cutoff(1), class = "cier_error_input")
  # Family 1 is buildable: current practice is the thing to beat, so a package that cannot
  # cut with a published number cannot compare itself against one.
  expect_s3_class(cier_cutoff("fixed", frac = 0.5), "cier_cutoff_spec")
  expect_identical(cier_cutoff("literal", value = 12)$params$value, 12)
  # A published number was calibrated on a whole survey or on a single scale, and applying
  # it to the other is a different rule -- so the object it was calibrated on is part of
  # the spec, and an object that is neither is a typed error.
  expect_identical(cier_cutoff("fixed", frac = 0.5, unit = "scale")$params$unit, "scale")
  expect_error(cier_cutoff("fixed", frac = 0.5, unit = "battery"),
               class = "cier_error_input")
  # `literal` states the threshold itself and there is no number cier could invent.
  expect_error(cier_cutoff("literal"), class = "cier_error_input")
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

# ---- grid x tie: the two knobs that change the answer without changing the rule ----
# Both are recorded on the index rather than left to the call site, because both move the
# flag set on their own: the grid decides which curve a knee is read off (chord ranges
# 5.85%-13.5% on one public sample by grid choice alone), the comparator decides which
# side of the cut a tie mass falls on. The matrix runs every selector declaring
# `supports_grid`, so a curve selector added without provenance fails here.


# ---- which selectors an index accepts ---------------------------------------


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
  # The list the error messages promise, checked against the registry.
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
