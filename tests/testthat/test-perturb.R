# The clean-row transformation layer: cier_perturb(), the two families, and the two
# properties that make it worth having at all -- the transformations are structurally outside
# the careless truth, and they take no draw from the stream that decides who is careless.
#
# Trust model: oracle-only for the value rules (each family's replacement is stated in one
# line and checked against it), plus contract tests for the firewall and the substreams.

pt_items <- function(n_items = 10L, reverse = TRUE, max = 5) {
  data.frame(scale = rep(c("E", "A"), each = n_items / 2L), max = max,
             reverse_keyed = if (reverse) rep(c(FALSE, TRUE), n_items / 2L) else FALSE)
}

pt_clean <- function(n = 60L, k = 10L, max = 5L, seed = 11L) {
  withr::with_seed(seed, matrix(sample.int(max, n * k, replace = TRUE), n, k))
}

# ---- the spec ---------------------------------------------------------------

test_that("cier_perturb validates families and fills the documented defaults", {
  spec <- cier_perturb(acquiescent = list(prevalence = 0.05),
                       slip = list(prevalence = 0.02))
  expect_s3_class(spec, "cier_perturb_spec")
  expect_identical(names(spec), c("acquiescent", "slip"))
  expect_identical(spec$acquiescent, list(prevalence = 0.05, prob = 0.4))
  expect_identical(spec$slip,
                   list(prevalence = 0.02, rate = 0.1, kind = "reverse", burst = 1L))
  # Families come back in a fixed order whatever order they were named in, so two specs
  # asking for the same thing print and compare the same way.
  expect_identical(names(cier_perturb(slip = list(prevalence = 0.02),
                                      midpoint = list(prevalence = 0.05))),
                   c("midpoint", "slip"))
})

test_that("cier_perturb refuses an empty call, a bad knob and a bad value", {
  expect_error(cier_perturb(), class = "cier_error_input")
  expect_error(cier_perturb(acquiescent = list(prevalence = 0.1, rate = 0.2)),
               class = "cier_error_input")                 # `rate` is the slip family's
  expect_error(cier_perturb(slip = list(prevalence = 0.1, kind = "typo")),
               class = "cier_error_input")
  expect_error(cier_perturb(midpoint = list(prevalence = 1.5)),
               class = "cier_error_input")
  expect_error(cier_perturb(slip = list(prevalence = 0.1, burst = 0)),
               class = "cier_error_input")
  expect_error(cier_perturb(acquiescent = list()), class = "cier_error_input")
  # A mistyped FAMILY name is what the constructor exists to catch, and R's own unused-
  # argument error is what catches it -- there is no list to silently ignore it in.
  expect_error(cier_perturb(acquiscent = list(prevalence = 0.1)))
})

test_that("a bare list is refused where a spec is wanted", {
  expect_error(
    cier_contaminate(pt_clean(20L), pt_items(), perturb = list(slip = list(prevalence = 1))),
    class = "cier_error_input"
  )
})

# ---- the firewall -----------------------------------------------------------

test_that("a perturbation moves no draw that decides who is careless", {
  # The property the whole substream split exists for: at one seed an unperturbed call, a
  # slip-prone call and a response-style call share a BIT-IDENTICAL careless set, onset set
  # and draw digest. Asserted against the MAIN stream, not merely between the families --
  # a family drawing off the main stream would move the careless set of every call that did
  # not request it, which is what makes "which families were requested" decide a result.
  clean <- pt_clean()
  items <- pt_items()
  plain <- cier_contaminate(clean, items, extent = "sustained", seed = 4L)
  slip <- cier_contaminate(clean, items, extent = "sustained", seed = 4L,
                           perturb = cier_perturb(slip = list(prevalence = 0.3,
                                                              rate = 0.2)))
  style <- cier_contaminate(clean, items, extent = "sustained", seed = 4L,
                            perturb = cier_perturb(extreme = list(prevalence = 0.3)))
  for (other in list(slip, style)) {
    expect_identical(other$truth$careless, plain$truth$careless)
    expect_identical(other$truth$onset, plain$truth$onset)
    expect_identical(other$truth$offset, plain$truth$offset)
    expect_identical(other$truth$digest, plain$truth$digest)
    expect_identical(other$truth$applied, plain$truth$applied)
  }
  # And the transformation did happen -- the clean copy is the perturbed matrix.
  expect_false(identical(slip$truth$clean, plain$truth$clean))
  expect_identical(plain$truth$perturb, NULL)
})

test_that("adding a second family moves neither the first family's draws nor the careless set", {
  clean <- pt_clean()
  items <- pt_items()
  one <- cier_contaminate(clean, items, seed = 5L,
                          perturb = cier_perturb(acquiescent = list(prevalence = 0.2)))
  two <- cier_contaminate(clean, items, seed = 5L,
                          perturb = cier_perturb(acquiescent = list(prevalence = 0.2),
                                                 slip = list(prevalence = 0.2)))
  expect_identical(two$truth$perturb$acquiescent, one$truth$perturb$acquiescent)
  expect_identical(two$truth$careless, one$truth$careless)
})

test_that("the perturbation masks are truth and are not carelessness", {
  clean <- pt_clean()
  out <- cier_contaminate(clean, pt_items(), prevalence = 0.1, seed = 6L,
                          perturb = cier_perturb(slip = list(prevalence = 0.5,
                                                             rate = 0.3,
                                                             kind = "noise")))
  truth <- out$truth
  rec <- truth$perturb$slip
  expect_true(any(rec$changed))
  expect_identical(dim(rec$applied), dim(clean))
  # THE FIREWALL, on the rows where it can be seen: a respondent nobody selected as careless
  # whose responses the slip moved. The transformation ran there and moved values, and
  # NEITHER careless mask may claim a cell of it -- routing the family through the mechanism
  # dispatcher would put every one of those cells into `applied`, and every sensitivity
  # figure computed from the masks would count a transformation nobody called careless.
  # Asserted on the slipped cells themselves rather than on the cells outside `applied`,
  # where `changed` is FALSE by construction and the guard could not fail.
  quiet <- !truth$careless
  expect_true(any(rec$changed[quiet, ]))
  expect_false(any(truth$applied[quiet, ]))
  expect_false(any(truth$changed[quiet, ]))
  # And the slip is in the BASELINE rather than in the cell masks: the clean copy carries it, so
  # the cell is not a difference for anything downstream to read as contamination.
  expect_identical(truth$clean[quiet, ], out$responses[quiet, ])
  expect_false(identical(truth$clean[quiet, ], clean[quiet, ]))
  # A slip-prone respondent may also be selected as careless, and the same holds on the
  # cells the mechanism did not reach there.
  untouched <- !truth$applied
  expect_identical(truth$clean[untouched], out$responses[untouched])
})

# ---- the value rules --------------------------------------------------------

test_that("a reverse slip is a no-op on a forward-keyed instrument and noise is not", {
  clean <- pt_clean()
  forward <- pt_items(reverse = FALSE)
  spec_rev <- cier_perturb(slip = list(prevalence = 1, rate = 0.5, kind = "reverse"))
  spec_noise <- cier_perturb(slip = list(prevalence = 1, rate = 0.5, kind = "noise"))
  rev_out <- cier_contaminate(clean, forward, prevalence = 0, seed = 8L,
                              perturb = spec_rev)
  noise_out <- cier_contaminate(clean, forward, prevalence = 0, seed = 8L,
                                perturb = spec_noise)
  # It RAN -- the applied mask is non-empty -- and left no trace, which is the gap the two
  # masks exist to measure and the reason `noise` ships beside it.
  expect_true(sum(rev_out$truth$perturb$slip$applied) > 0L)
  expect_identical(sum(rev_out$truth$perturb$slip$changed), 0L)
  expect_identical(rev_out$truth$clean, clean)
  expect_true(sum(noise_out$truth$perturb$slip$changed) > 0L)
  # On a half-keyed battery the reverse slip lands only on the reverse-keyed items, which is
  # the keying interaction it carries.
  keyed <- cier_contaminate(clean, pt_items(), prevalence = 0, seed = 8L,
                            perturb = spec_rev)
  moved <- colSums(keyed$truth$perturb$slip$changed) > 0L
  expect_identical(moved, pt_items()$reverse_keyed)
})

test_that("a slipped reverse item is its own reflection and a noise slip moves one category", {
  clean <- pt_clean()
  items <- pt_items()
  out <- cier_contaminate(clean, items, prevalence = 0, seed = 9L,
                          perturb = cier_perturb(slip = list(prevalence = 1, rate = 0.5)))
  cells <- which(out$truth$perturb$slip$changed)
  expect_true(length(cells) > 0L)
  item <- ((cells - 1L) %/% nrow(clean)) + 1L
  expect_identical(out$truth$clean[cells], 1L + 5L - clean[cells])
  noise <- cier_contaminate(clean, items, prevalence = 0, seed = 9L,
                            perturb = cier_perturb(slip = list(prevalence = 1, rate = 0.5,
                                                               kind = "noise")))
  nc <- which(noise$truth$perturb$slip$changed)
  expect_true(all(abs(noise$truth$clean[nc] - clean[nc]) == 1L))
  expect_true(all(noise$truth$clean >= 1L & noise$truth$clean <= 5L))
})

test_that("a style is directional and a slip is not, which is why both exist", {
  # The sentence the roxygen carries, as a measurement: an acquiescent shift moves the mean
  # and an extreme responder is perfectly consistent (their within-person SD RISES, never
  # falls), while a slip leaves the mean where it was and inflates inconsistency.
  clean <- pt_clean(n = 400L)
  items <- pt_items()
  base <- mean(clean)
  acq <- cier_contaminate(clean, items, prevalence = 0, seed = 12L,
                          perturb = cier_perturb(acquiescent = list(prevalence = 1,
                                                                    prob = 0.5)))$truth$clean
  expect_gt(mean(acq), base)
  ext <- cier_contaminate(clean, items, prevalence = 0, seed = 12L,
                          perturb = cier_perturb(extreme = list(prevalence = 1,
                                                                prob = 0.5)))$truth$clean
  mid <- cier_contaminate(clean, items, prevalence = 0, seed = 12L,
                          perturb = cier_perturb(midpoint = list(prevalence = 1,
                                                                 prob = 0.5)))$truth$clean
  spread <- function(x) mean(matrixStats::rowSds(x))
  expect_gt(spread(ext), spread(clean))
  expect_lt(spread(mid), spread(clean))
  slip <- cier_contaminate(clean, items, prevalence = 0, seed = 12L,
                           perturb = cier_perturb(slip = list(prevalence = 1, rate = 0.4,
                                                              kind = "noise")))$truth$clean
  expect_lt(abs(mean(slip) - base), 0.05)
})

test_that("midpoint holds at both parities and never leaves the item range", {
  # At an even option count there is no exact midpoint, so the two central options do not
  # move; at an odd one the exact midpoint is already there. Both are the same one-line rule.
  clean6 <- pt_clean(n = 200L, max = 6L)
  out6 <- cier_contaminate(clean6, pt_items(max = 6), prevalence = 0, seed = 13L,
                           perturb = cier_perturb(midpoint = list(prevalence = 1,
                                                                  prob = 1)))
  rec <- out6$truth$perturb$midpoint
  central <- clean6 %in% c(3L, 4L)
  expect_identical(sum(rec$changed[matrix(central, nrow(clean6))]), 0L)
  expect_true(all(out6$truth$clean >= 1L & out6$truth$clean <= 6L))
  clean5 <- pt_clean(n = 200L)
  out5 <- cier_contaminate(clean5, pt_items(), prevalence = 0, seed = 13L,
                           perturb = cier_perturb(midpoint = list(prevalence = 1,
                                                                  prob = 1)))
  expect_identical(sum(out5$truth$clean == 3L) > sum(clean5 == 3L), TRUE)
})

test_that("prevalence and rate are different quantities and both are settable", {
  clean <- pt_clean(n = 200L)
  items <- pt_items()
  carriers <- function(rate) {
    out <- cier_contaminate(clean, items, prevalence = 0, seed = 14L,
                            perturb = cier_perturb(slip = list(prevalence = 0.25,
                                                               rate = rate,
                                                               kind = "noise")))
    c(people = sum(out$truth$perturb$slip$respondent),
      cells = sum(out$truth$perturb$slip$applied))
  }
  low <- carriers(0.05)
  high <- carriers(0.5)
  expect_identical(low[["people"]], 50L)                   # exactly 0.25 * 200
  expect_identical(high[["people"]], 50L)                  # unchanged by the rate
  expect_gt(high[["cells"]], 5 * low[["cells"]])
})

test_that("a missing response is never shifted or slipped", {
  clean <- pt_clean()
  clean[1:10, 1:3] <- NA_integer_
  out <- cier_contaminate(clean, pt_items(), prevalence = 0, seed = 15L,
                          perturb = cier_perturb(acquiescent = list(prevalence = 1,
                                                                    prob = 1)))
  expect_identical(sum(out$truth$perturb$acquiescent$applied[1:10, 1:3]), 0L)
  expect_true(all(is.na(out$truth$clean[1:10, 1:3])))
})

# ---- bursts and the presented sequence --------------------------------------

test_that("a slip burst runs over presented positions and refuses crossed layouts", {
  clean <- pt_clean()
  items <- pt_items()
  burst <- cier_perturb(slip = list(prevalence = 1, rate = 0.05, kind = "noise",
                                    burst = 4L))
  out <- cier_contaminate(clean, items, prevalence = 0, seed = 16L, perturb = burst,
                          order = list(rule = "permute", per = "respondent"))
  position <- out$order$position
  applied <- out$truth$perturb$slip$applied
  # Contiguity is a property of the PRESENTED sequence, not of the columns. Every maximal run
  # of marked slots is a union of length-`burst` runs, so it is at least `burst` long unless
  # the sequence ended first -- and runs may merge, so there is no upper bound to assert.
  run_lengths <- function(i) {
    slots <- sort(position[i, applied[i, ]])
    if (length(slots) == 0L) return(NULL)
    grp <- cumsum(c(1L, diff(slots) != 1L))
    data.frame(len = as.integer(table(grp)), end = as.integer(tapply(slots, grp, max)))
  }
  runs <- do.call(rbind, lapply(seq_len(nrow(clean)), run_lengths))
  expect_true(all(runs$len >= 4L | runs$end > ncol(clean) - 4L))
  expect_true(any(runs$len >= 4L))
  # In COLUMN space the same cells are scattered, which is what makes this a sequence
  # property rather than a matrix one.
  column_runs <- max(vapply(seq_len(nrow(clean)), function(i) {
    slots <- which(applied[i, ])
    if (length(slots) < 2L) 0L else max(as.integer(table(cumsum(c(1L, diff(slots) != 1L)))))
  }, integer(1L)))
  expect_lt(column_runs, max(runs$len))
  # Independent slips (the default) need no sequence, so they cross freely; a run does not.
  expect_error(
    cier_contaminate(clean, items, perturb = burst, seed = 1L,
                     order = list(a = list(rule = "blocked"), b = list(rule = "rotate"))),
    class = "cier_error_perturb_layout"
  )
  expect_no_error(
    cier_contaminate(clean, items, seed = 1L,
                     perturb = cier_perturb(slip = list(prevalence = 0.5)),
                     order = list(a = list(rule = "blocked"), b = list(rule = "rotate")))
  )
})

# ---- printing ---------------------------------------------------------------

test_that("the spec and the perturbed truth container print", {
  skip_on_cran()
  expect_snapshot({
    cier_perturb(acquiescent = list(prevalence = 0.05, prob = 0.4),
                 slip = list(prevalence = 0.02, rate = 0.10, kind = "reverse"))
    cier_contaminate(pt_clean(40L), pt_items(), prevalence = 0.2, seed = 3L,
                     perturb = cier_perturb(slip = list(prevalence = 0.1)))$truth
  })
})
