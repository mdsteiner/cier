# The registered contamination mechanisms: that each one IS the parameterisation it claims to
# be, that every definition naming "the middle" or "one end" holds at both parities of k and
# on a battery whose items differ in width, and that the item-anchored mechanism reads the
# unperturbed copy.
#
# The oracles re-derive the half-ranges, the adjacent pairs and the per-item walk from their
# definitions, never from the production helper.

source(test_path("..", "reference", "ref-sim-patterns.R"))

mech_items <- function(k = 5L, p = 12L, scales = 3L) {
  data.frame(scale = rep(LETTERS[seq_len(scales)], length.out = p), max = k)
}

mech_matrix <- function(n = 40L, p = 12L, k = 5L, seed = 21L) {
  withr::with_seed(seed, matrix(sample.int(k, n * p, replace = TRUE), n, p))
}

# The values a mechanism actually wrote, over the cells it was applied to.
planted_values <- function(out) {
  truth <- contamination_truth(out)
  out$responses[truth$applied]
}

# One careless row's whole sequence, for a mechanism that walks it.
planted_row <- function(out, row = NULL) {
  truth <- contamination_truth(out)
  row <- row %||% which(truth$careless)[[1L]]
  out$responses[row, ]
}

# ---- the registry ------------------------------------------------------------

test_that("every mechanism resolves to a producer, and the registered ones take no knobs", {
  ids <- contaminate_mechanisms()
  expect_true(all(c("random", "marginal", "permute", "random_upper", "random_lower",
                    "straightline_uniform", "straightline_low", "straightline_high",
                    "alternating", "adjacent_low", "adjacent_mid", "adjacent_high",
                    "staircase", "mixed", "mixed_family", "mixture", "donor") %in% ids))
  knobs <- contaminate_knob_names()
  expect_identical(names(knobs), ids)
  # A mixture resolves one member at a time and has no producer of its own, so the set of
  # mixtures is read off the registry rather than listed here, where it would go stale --
  # the caller's own slot, which names no members until a call gives it some, included.
  mixtures <- setdiff(ids, contaminate_atomic_mechanisms())
  expect_setequal(mixtures, c("mixed", "mixed_family", "mixture"))
  for (id in setdiff(ids, mixtures)) {
    spec <- contaminate_resolve_mechanism(id, list(), rep(1L, 4L), rep(5L, 4L), 3L)
    expect_true(is.function(spec$producer), info = id)
  }
  # A registered parameterisation IS its parameters, so a knob would produce something else
  # under its name -- the two whose parameters are DRAWN per respondent included.
  for (id in c("staircase", "seesaw", "moving_straightline", "adjacent_mid",
               "random_upper", "straightline_low", mixtures)) {
    expect_length(knobs[[id]], 0L)
  }
  expect_setequal(knobs$alternating,
                  c("period", "values", "start_offset", "break_prob"))
  # `break_prob` is the contamination layer's, so it reaches the mechanisms that write a
  # sequence and no producer's own allowlist.
  expect_false("break_prob" %in% unlist(sim_pattern_knob_names()))
  expect_setequal(names(Filter(function(k) "break_prob" %in% k, knobs)),
                  c("straightline", "alternating", "midpoint", "extreme",
                    "diagonal", "markov"))
})

test_that("a per-respondent parameterisation is resolved for every row of the block", {
  # `seesaw` and `moving_straightline` have no literal to register -- "drawn per person" IS
  # the definition -- so the table draws them, and it must draw one per row rather than one
  # for the block.
  mins <- rep(1L, 6L)
  maxs <- rep(5L, 6L)
  spec <- withr::with_seed(4L,
                           contaminate_resolve_mechanism("seesaw", list(), mins, maxs, 50L))
  expect_length(spec$params$lo, 50L)
  expect_length(spec$params$hi, 50L)
  expect_true(all(spec$params$lo < spec$params$hi))
  expect_true(all(spec$params$lo >= 1L & spec$params$hi <= 5L))
  # Every pair, not a fixed window that happens to vary.
  expect_gt(length(unique(paste(spec$params$lo, spec$params$hi))), 1L)
  hold <- withr::with_seed(4L, {
    contaminate_resolve_mechanism("moving_straightline", list(), mins, maxs, 50L)$params$hold
  })
  expect_length(hold, 50L)
  expect_true(all(hold >= 2L & hold <= 10L))
})

test_that("an unknown mechanism and a knob on a registered one are typed errors", {
  x <- mech_matrix()
  items <- mech_items()
  expect_error(cier_contaminate(x, items, mechanism = "staircase_down"),
               class = "cier_error_input")
  expect_error(
    cier_contaminate(x, items, mechanism = "staircase",
                     mechanism_params = list(staircase = list(step = 2L))),
    class = "cier_error_input"
  )
  expect_no_error(cier_contaminate(x, items, mechanism = "staircase", seed = 1))
})

# ---- the mapping onto the block producers ------------------------------------

test_that("staircase is the diagonal at step 1 from category 1, bouncing", {
  args <- list(mech_matrix(), mech_items(), prevalence = 0.3, extent = "full", seed = 2)
  registered <- do.call(cier_contaminate, c(args, list(mechanism = "staircase")))
  by_hand <- do.call(cier_contaminate, c(
    args, list(mechanism = "diagonal",
               mechanism_params = list(diagonal = list(step = 1L, start = 1L,
                                                       bounce = TRUE)))
  ))
  expect_identical(registered$responses, by_hand$responses)
  # The registered walk itself, against the closed form: 1..k and back, from the bottom.
  expect_identical(as.integer(planted_row(registered)),
                   ref_diagonal_bounce(1L, 1L, 5L, 12L))
})

test_that("the staircase writes the same walk wherever the onset falls", {
  # The walk starts at the bottom category at the first item it touches, so every careless
  # respondent's run IS the same sequence however long it is -- which is what makes a
  # reference value for this mechanism one number rather than one per onset.
  items <- mech_items(p = 12L, scales = 1L)
  out <- cier_contaminate(matrix(1L, 30L, 12L), items, prevalence = 1,
                          mechanism = "staircase", extent = "sustained", seed = 18)
  truth <- contamination_truth(out)
  runs <- unique(vapply(seq_len(30L), function(i) {
    run <- as.integer(out$responses[i, truth$applied[i, ]])
    identical(run, ref_diagonal_bounce(1L, 1L, 5L, length(run)))
  }, logical(1L)))
  expect_identical(runs, TRUE)
  expect_gt(length(unique(rowSums(truth$applied))), 1L)     # the onsets did differ
})

test_that("the seesaw turns between two drawn categories and repeats no value", {
  # The staircase with its window drawn instead of fixed at the ends. Each respondent's run
  # therefore covers part of the scale, and which part is theirs.
  items <- mech_items(p = 16L, scales = 1L)
  out <- cier_contaminate(mech_matrix(n = 60L, p = 16L), items, prevalence = 1,
                          mechanism = "seesaw", extent = "full", seed = 12)
  runs <- lapply(seq_len(60L), function(i) as.integer(out$responses[i, ]))
  windows <- vapply(runs, function(r) paste(range(r), collapse = "-"), character(1L))
  expect_gt(length(unique(windows)), 3L)                    # drawn, not fixed
  # A step-of-one walk never repeats a value, whatever its window -- that is the whole
  # contrast with the moving straightline.
  expect_true(all(vapply(runs, function(r) all(diff(r) != 0L), logical(1L))))
  # ...and it is the general walk on that respondent's own window, at SOME phase -- the
  # phase is drawn and is not recoverable from the sequence, so the claim is that one of
  # the five reproduces the row exactly, not that a guessed one does.
  for (r in runs[1:5]) {
    matches <- vapply(seq_len(5L), function(s) {
      identical(r, ref_diagonal_window(s, 1L, rep(1L, 16L), rep(5L, 16L), 0:15, TRUE,
                                       lo = min(r), hi = max(r)))
    }, logical(1L))
    expect_true(any(matches))
  }
})

test_that("the moving straightline holds each category for a run of two to ten", {
  items <- mech_items(p = 30L, scales = 1L)
  out <- cier_contaminate(mech_matrix(n = 60L, p = 30L), items, prevalence = 1,
                          mechanism = "moving_straightline", extent = "full", seed = 12)
  holds <- vapply(seq_len(60L), function(i) {
    r <- as.integer(out$responses[i, ])
    # Every interior run IS the hold -- the walk steps to a new category every `hold`
    # positions, and the turn is no exception. Only the first and last are truncated, by the
    # phase and by the sequence end, so they are dropped.
    min(utils::head(rle(r)$lengths[-1L], -1L))
  }, integer(1L))
  expect_true(all(holds >= 2L & holds <= 10L))
  expect_gt(length(unique(holds)), 3L)                      # drawn per person
  # Where the seesaw repeats no value at all, this one repeats every one of them: that is
  # what separates the two for any statistic that reads runs.
  seesaw <- cier_contaminate(mech_matrix(n = 60L, p = 30L), items, prevalence = 1,
                             mechanism = "seesaw", extent = "full", seed = 12)
  longest <- function(o) {
    max(vapply(seq_len(60L), function(i) max(rle(as.integer(o$responses[i, ]))$lengths),
               integer(1L)))
  }
  expect_identical(longest(seesaw), 1L)
  expect_gte(longest(out), 2L)
  # The hold is the respondent's, so it survives a prevalence they were not drawn at: a
  # parameter drawn for the SELECTED rows would take its value from where a person landed in
  # the careless set, and every paired contrast would carry that noise. The run's opening
  # value cannot show a hold, so it is read off the planted runs.
  fewer <- cier_contaminate(mech_matrix(n = 60L, p = 30L), items, prevalence = 0.5,
                            mechanism = "moving_straightline", extent = "full", seed = 12)
  shared <- which(rowSums(contamination_truth(fewer)$applied) > 0L)
  expect_gt(length(shared), 5L)
  hold_of <- function(o, i) {
    min(utils::head(rle(as.integer(o$responses[i, ]))$lengths[-1L], -1L))
  }
  expect_identical(vapply(shared, hold_of, integer(1L), o = out),
                   vapply(shared, hold_of, integer(1L), o = fewer))
})

test_that("the endpoint alternation is the two endpoints, per item", {
  args <- list(mech_matrix(), mech_items(), prevalence = 0.3, extent = "full", seed = 3)
  registered <- do.call(cier_contaminate, c(args, list(mechanism = "alternating")))
  by_hand <- do.call(cier_contaminate, c(
    args, list(mechanism = "alternating",
               mechanism_params = list(alternating = list(period = 2L,
                                                          values = c(1L, 5L))))
  ))
  expect_identical(registered$responses, by_hand$responses)
  expect_setequal(planted_values(registered), c(1L, 5L))
})

test_that("the adjacent pairs are neighbouring categories at both parities of k", {
  for (k in c(5L, 6L)) {
    for (where in c("low", "mid", "high")) {
      out <- cier_contaminate(mech_matrix(k = k), mech_items(k = k), prevalence = 0.3,
                              mechanism = paste0("adjacent_", where), extent = "full",
                              seed = 4)
      oracle <- ref_adjacent_pair(k, if (where == "mid") "middle" else where)
      expect_setequal(planted_values(out), oracle)
      # Adjacent means adjacent: the longest run is one response, so an upper-tail
      # LongString cannot see it, which is the reason this pair exists.
      row <- planted_row(out)
      expect_identical(max(rle(as.integer(row))$lengths), 1L)
      expect_identical(diff(sort(unique(as.integer(row)))), 1L)
    }
  }
  # The middle pair straddles at even k and takes the midpoint and the category above it at
  # odd k -- {3, 4} at k = 5 and k = 6 alike, and the two are different claims.
  expect_identical(ref_adjacent_pair(5L, "middle"), c(3L, 4L))
  expect_identical(ref_adjacent_pair(6L, "middle"), c(3L, 4L))
})

test_that("the half-ranges exclude the central category at odd k and split evenly at even k", {
  for (k in c(5L, 6L)) {
    for (half in c("upper", "lower")) {
      out <- cier_contaminate(mech_matrix(n = 80L, k = k), mech_items(k = k),
                              prevalence = 0.9, mechanism = paste0("random_", half),
                              extent = "full", seed = 5)
      expect_setequal(planted_values(out), ref_half_range(k, half))
    }
  }
  expect_identical(as.integer(ref_half_range(5L, "upper")), c(4L, 5L))
  expect_identical(as.integer(ref_half_range(5L, "lower")), c(1L, 2L))
  expect_identical(as.integer(ref_half_range(6L, "upper")), c(4L, 5L, 6L))
  expect_identical(as.integer(ref_half_range(6L, "lower")), c(1L, 2L, 3L))
})

test_that("the straightlines repeat one category, drawn uniformly or tilted", {
  drawn <- function(mechanism, k = 5L) {
    out <- cier_contaminate(mech_matrix(n = 400L, k = k), mech_items(k = k),
                            prevalence = 1, mechanism = mechanism, extent = "full",
                            seed = 6)
    # One category per person, so the row maximum IS the repeated category.
    matrixStats::rowMaxs(out$responses)
  }
  for (mechanism in c("straightline_uniform", "straightline_low", "straightline_high")) {
    out <- cier_contaminate(mech_matrix(), mech_items(), prevalence = 0.3,
                            mechanism = mechanism, extent = "full", seed = 6)
    row <- planted_row(out)
    expect_length(unique(as.integer(row)), 1L)
  }
  # Every category is reachable and the tilts move the mean in opposite directions -- the
  # continuous position draw would give the two endpoints half weight instead.
  uniform <- drawn("straightline_uniform")
  expect_setequal(uniform, 1:5)
  expect_lt(mean(drawn("straightline_low")), mean(uniform))
  expect_gt(mean(drawn("straightline_high")), mean(uniform))
})

test_that("the mixture draws one member per person and records which", {
  out <- cier_contaminate(mech_matrix(n = 120L), mech_items(), prevalence = 1,
                          mechanism = "mixed", extent = "full", seed = 7)
  truth <- contamination_truth(out)
  planted <- truth$applied_by[truth$applied]
  expect_setequal(planted, c("random", "straightline_uniform", "staircase"))
  # One member per PERSON, not per cell: a respondent's whole run is one mechanism.
  per_row <- apply(truth$applied_by, 1L, function(row) length(unique(row)))
  expect_true(all(per_row == 1L))
  # And it is a mixture rather than a relabelling: the three members plant differently.
  straight <- rowSums(truth$applied_by == "straightline_uniform") > 0L
  expect_true(all(matrixStats::rowSds(out$responses[straight, , drop = FALSE]) == 0))
})

test_that("the uniform mixture draws over its member ids and carries no weights", {
  # The oracle IS the unweighted draw, so this pins that nothing about `mixed` moved when a
  # weighted mixture joined the registry.
  members <- contaminate_mechanism_table()$mixed$mixture
  expect_null(contaminate_mechanism_table()$mixed$weights)
  drawn <- withr::with_seed(31L, contaminate_draw_mixture("mixed", 2000L))
  oracle <- withr::with_seed(31L, {
    members[sample.int(length(members), 2000L, replace = TRUE)]
  })
  expect_identical(drawn, oracle)
})

test_that("the family mixture weights the behaviours equally, not the member ids", {
  entry <- contaminate_mechanism_table()$mixed_family
  families <- contaminate_mechanism_families()
  expect_identical(entry$mixture, unlist(families, use.names = FALSE))
  # Nine random, straightline and walk variants at 1/12 and four alternating ones at 1/16:
  # four equally likely behaviours, whatever the number of variants in each.
  expect_equal(entry$weights, c(rep(1 / 12, 6L), rep(1 / 16, 4L), rep(1 / 12, 3L)))
  expect_equal(sum(entry$weights), 1)
  expect_equal(as.numeric(tapply(entry$weights, rep(names(families), lengths(families)),
                                 sum)),
               rep(0.25, 4L))
  # The grouping is the argument, not a hard-coded table: halve one family's weight and its
  # variants halve with it, which is what a caller-supplied grouping would need.
  tilted <- contaminate_family_mixture(families, c(1, 1, 1, 0.5))
  expect_equal(tilted$weights[[11L]], 1 / 21)
  expect_equal(sum(tilted$weights), 1)
})

test_that("the family mixture plants its members in those proportions", {
  # A binomial band on the realised share rather than a chosen tolerance: at 200,000 draws
  # three SE on the rarest member is about 0.002, so the assertion is about the weights and
  # not about which draw the seed gave.
  n_draws <- 200000L
  drawn <- withr::with_seed(32L, contaminate_draw_mixture("mixed_family", n_draws))
  entry <- contaminate_mechanism_table()$mixed_family
  realised <- as.numeric(table(drawn)[entry$mixture]) / n_draws
  band <- 3 * sqrt(entry$weights * (1 - entry$weights) / n_draws)
  expect_true(all(abs(realised - entry$weights) < band))
})

test_that("the family mixture records the variant it planted in each respondent", {
  # A per-person label naming only the FAMILY would leave the variant shares unrecoverable,
  # so the whole point of weighting by family would be unreportable. The shares themselves are
  # pinned on the draw above; here the claim is that every one of them reaches the container.
  out <- cier_contaminate(mech_matrix(n = 400L), mech_items(), prevalence = 1,
                          mechanism = "mixed_family", extent = "full", seed = 19)
  truth <- contamination_truth(out)
  members <- contaminate_mechanism_table()$mixed_family$mixture
  expect_setequal(unique(truth$applied_by[truth$applied]), members)
  # One member per PERSON, not per cell.
  per_row <- apply(truth$applied_by, 1L, function(row) length(unique(row)))
  expect_true(all(per_row == 1L))
  families <- contaminate_mechanism_families()
  family <- rep(names(families), lengths(families))[match(truth$applied_by[, 1L], members)]
  expect_setequal(unique(family), names(families))
})

# ---- a battery whose items differ in width -----------------------------------

test_that("every mechanism stays inside each item's own range on a mixed battery", {
  # A questionnaire that mixes 4-, 5- and 7-option items is ordinary, and there "the middle"
  # and "one end" differ between COLUMNS of the same matrix.
  maxs <- rep(c(4L, 7L, 5L), each = 4L)
  items <- data.frame(scale = rep(c("A", "B", "C"), each = 4L), max = maxs)
  x <- withr::with_seed(22L, {
    matrix(vapply(rep(maxs, each = 40L), function(m) sample.int(m, 1L), integer(1L)),
           40L, 12L)
  })
  for (mechanism in setdiff(contaminate_mechanisms(), c("markov", "donor"))) {
    out <- cier_contaminate(x, items, prevalence = 0.5, mechanism = mechanism,
                            mixture = sweep_mixture(mechanism),
                            extent = "sustained", seed = 8)
    for (j in seq_along(maxs)) {
      values <- out$responses[, j]
      expect_true(all(values >= 1L & values <= maxs[[j]]), info = mechanism)
    }
  }
})

test_that("a mixed battery does not put the wide items' upper categories out of reach", {
  # A single lattice at min(k) capped every sequential mechanism at the narrowest item's top
  # category, which is where a seven-option item's 5, 6 and 7 went.
  maxs <- rep(c(4L, 7L), each = 6L)
  items <- data.frame(scale = rep(c("A", "B"), each = 6L), max = maxs)
  x <- matrix(1L, 20L, 12L)
  for (mechanism in c("staircase", "alternating", "adjacent_high", "random_upper")) {
    out <- cier_contaminate(x, items, prevalence = 1, mechanism = mechanism,
                            extent = "full", seed = 9)
    expect_gt(max(out$responses[, 7:12]), 4L, label = mechanism)
  }
  # And the pair an adjacent mechanism writes is adjacent in EACH item's categories.
  out <- cier_contaminate(x, items, prevalence = 1, mechanism = "adjacent_high",
                          extent = "full", seed = 9)
  expect_setequal(out$responses[, 1L], ref_adjacent_pair(4L, "high"))
  expect_setequal(out$responses[, 7L], ref_adjacent_pair(7L, "high"))
})

test_that("a markov mechanism refuses a battery of mixed width rather than collapsing it", {
  items <- data.frame(scale = rep(c("A", "B"), each = 6L), max = rep(c(4L, 7L), each = 6L))
  expect_error(
    cier_contaminate(mech_matrix(p = 12L, k = 4L), items, mechanism = "markov", seed = 10),
    class = "cier_error_mixed_lattice"
  )
  # It refuses on the requested SET, before any draw, so the refusal cannot depend on where
  # a careless run happened to land.
  expect_error(
    cier_contaminate(mech_matrix(p = 12L, k = 4L), items, prevalence = 0,
                     mechanism = "markov", seed = 10),
    class = "cier_error_mixed_lattice"
  )
  expect_no_error(cier_contaminate(mech_matrix(p = 12L, k = 4L), mech_items(k = 4L),
                                   mechanism = "markov", seed = 10))
})

# ---- item-marginal random ----------------------------------------------------

test_that("item-marginal replacement draws from that item's own clean marginal", {
  # A column carrying one category can only be replaced by it; a column carrying two can
  # only be replaced by those two, whatever `max` allows.
  items <- mech_items(p = 3L, scales = 1L)
  x <- cbind(rep(2L, 60L), rep(c(1L, 5L), each = 30L), rep(c(3L, 4L), 30L))
  out <- cier_contaminate(x, items, prevalence = 1, mechanism = "marginal",
                          extent = "full", seed = 11)
  expect_identical(unique(out$responses[, 1L]), 2L)
  expect_setequal(out$responses[, 2L], c(1L, 5L))
  expect_setequal(out$responses[, 3L], c(3L, 4L))
  # A constant column is unchanged everywhere: the marginal has nothing else in it.
  truth <- contamination_truth(out)
  expect_false(any(truth$changed[, 1L]))
})

test_that("the marginal comes from the unperturbed copy of this replicate", {
  # THE TRAP. The marginal is the item's over the whole clean column -- not the careless
  # rows', and not the partly-written matrix's. Two clean copies differing ONLY in the rows
  # nobody contaminates must therefore plant different values, at the same seed, on the same
  # careless set: a mechanism reading its own output, or reading only the rows it writes,
  # cannot tell them apart.
  items <- mech_items(p = 6L, scales = 2L)
  base <- matrix(3L, 40L, 6L)
  plant <- function(x) {
    cier_contaminate(x, items, prevalence = 0.25, mechanism = "marginal",
                     extent = "full", seed = 12)
  }
  # Who becomes careless is a draw over rows, so it is the same set in both copies.
  careless <- contamination_truth(plant(base))$careless
  a <- base
  b <- base
  b[!careless, 1L] <- 5L        # the ONLY difference, and it is in rows nobody contaminates
  out_a <- plant(a)
  out_b <- plant(b)
  expect_identical(contamination_truth(out_a)$careless, careless)
  expect_identical(contamination_truth(out_b)$careless, careless)
  expect_identical(unique(out_a$responses[careless, 1L]), 3L)
  expect_true(5L %in% out_b$responses[careless, 1L])
  # The careless rows' own clean values are identical in the two copies, so a marginal taken
  # from the rows being written -- or from anything downstream of them -- cannot tell the two
  # calls apart, and both would plant 3.
  expect_identical(a[careless, 1L], b[careless, 1L])
})

test_that("the share of selected cells left unchanged tracks the clean collision rate", {
  # sum(p^2) on the clean copy is the share a marginal replacement leaves unchanged, and it
  # must not move with prevalence -- if it did, the mechanism would be a function of its own
  # output and the data would get harder or easier for a reason unrelated to carelessness.
  #
  # POOLED OVER REPLICATES, AND THE BAND IS COMPUTED RATHER THAN CHOSEN. The realised share
  # is a binomial proportion over the applied cells, so its sampling error is known in
  # closed form -- and at prevalence 0.05 one call applies only 100 cells, where one SE is
  # 0.05. A fixed tolerance of that size is a coin flip dressed as an assertion: it passes
  # or fails on which draw the seed happened to give, not on whether the mechanism tracks
  # its marginals. Pooling replicates shrinks the SE by sqrt(R) at both prevalences, and
  # a 3-SE band on the pooled count is then a statement about the mechanism.
  items <- mech_items(p = 10L, scales = 2L)
  # A peaked battery: 70% of the mass on one category, so sum(p^2) is far above 1/k.
  x <- withr::with_seed(23L, {
    matrix(sample(c(rep(1L, 7L), 2L, 3L, 4L), 200L * 10L, replace = TRUE), 200L, 10L)
  })
  expected <- contamination_truth(
    cier_contaminate(x, items, prevalence = 0.05, mechanism = "marginal", seed = 13)
  )$selected$expected_unchanged
  replicates <- 1:10
  for (prevalence in c(0.05, 0.9)) {
    pooled <- vapply(replicates, function(t) {
      truth <- contamination_truth(
        cier_contaminate(x, items, prevalence = prevalence, mechanism = "marginal",
                         extent = "full", replicate = t, seed = 13)
      )
      c(applied = sum(truth$applied), unchanged = sum(truth$applied) - sum(truth$changed))
    }, numeric(2L))
    cells <- sum(pooled["applied", ])
    rate <- sum(pooled["unchanged", ]) / cells
    # Absolute, not expect_equal(tolerance = ): that tolerance is a RELATIVE difference,
    # which on a proportion of 0.53 would silently halve the band back into flaky territory.
    band <- 3 * sqrt(expected * (1 - expected) / cells)
    expect_lt(abs(rate - expected), band,
              label = sprintf("|realised - sum(p^2)| at prevalence %g (%d cells)",
                              prevalence, cells))
  }
})

test_that("item-marginal replacement preserves the item means and damages the covariance", {
  items <- mech_items(p = 12L, scales = 3L)
  x <- mech_matrix(n = 300L)
  marginal <- cier_contaminate(x, items, prevalence = 0.5, mechanism = "marginal",
                               extent = "full", seed = 14)
  uniform <- cier_contaminate(x, items, prevalence = 0.5, mechanism = "random",
                              extent = "full", seed = 14)
  damage <- contamination_truth(marginal)$damage
  expect_lt(damage[["mean_shift_mean"]], 0.25)
  expect_gt(damage[["inter_item_r_change_abs"]], 0)
  # Both destroy the covariance; only the marginal one leaves the marginals where they were.
  expect_lt(damage[["sd_shift_mean"]],
            contamination_truth(uniform)$damage[["sd_shift_mean"]])
})

# ---- the within-item permutation ---------------------------------------------

# Whether every item's realised distribution is exactly what it was, as a multiset. This is
# the whole claim the mechanism exists to make, so it is asserted by identity and never by
# a mean or a tolerance: a mean can agree while the distribution behind it has moved.
same_marginals <- function(clean, contaminated) {
  all(vapply(seq_len(ncol(clean)),
             function(j) identical(sort(clean[, j]), sort(contaminated[, j])),
             logical(1L)))
}

test_that("the permutation holds every item's realised marginal exactly, at any extent", {
  items <- mech_items(p = 12L, scales = 3L)
  x <- mech_matrix(n = 200L)
  for (extent in c("full", "sustained")) {
    for (prevalence in c(0.15, 1)) {
      out <- cier_contaminate(x, items, prevalence = prevalence, mechanism = "permute",
                              extent = extent, seed = 41)
      expect_true(same_marginals(x, out$responses),
                  label = sprintf("permute at %s, prevalence %g", extent, prevalence))
      # It did work: a partial extent that changed nothing would pass the line above.
      expect_gt(sum(contamination_truth(out)$changed), 0L)
    }
  }
  # The distinction the pair exists for. Drawing WITH replacement holds the marginal in
  # expectation, so a single sample's columns move -- by little, but by something.
  drawn <- cier_contaminate(x, items, prevalence = 1, mechanism = "marginal",
                            extent = "full", seed = 41)
  expect_false(same_marginals(x, drawn$responses))
})

test_that("the permutation destroys the covariance it leaves the marginals alone", {
  items <- mech_items(p = 12L, scales = 3L)
  # A battery with real inter-item structure, so there is something to destroy.
  x <- cier_simulate(300L, items, prevalence = 0, seed = 42)$responses
  out <- cier_contaminate(x, items, prevalence = 1, mechanism = "permute",
                          extent = "full", seed = 43)
  damage <- contamination_truth(out)$damage
  expect_equal(damage[["mean_shift_max"]], 0)
  expect_equal(damage[["sd_shift_max"]], 0)
  expect_gt(damage[["inter_item_r_change_abs"]], 0)
})

test_that("a permuted cell that receives its own value is applied and not changed", {
  # The two masks keep exactly this apart, and a permutation is where the difference is
  # largest: an item carrying few distinct values returns many cells to themselves.
  items <- mech_items(p = 4L, scales = 1L)
  x <- matrix(rep(c(1L, 1L, 1L, 5L), each = 40L), 40L, 4L)
  out <- cier_contaminate(x, items, prevalence = 1, mechanism = "permute",
                          extent = "full", seed = 44)
  truth <- contamination_truth(out)
  expect_true(all(truth$applied))
  # A constant column can only return every cell to itself.
  expect_false(any(truth$changed[, 1L]))
  expect_identical(out$responses, x)
})

test_that("the permutation leaves the gaps where they are under either reading", {
  items <- mech_items(p = 8L, scales = 2L)
  x <- mech_matrix(n = 60L, p = 8L)
  x[cbind(c(3L, 9L, 40L), c(2L, 5L, 7L))] <- NA_integer_
  for (preserve in c(TRUE, FALSE)) {
    out <- cier_contaminate(x, items, prevalence = 1, mechanism = "permute",
                            extent = "full", preserve_missing = preserve, seed = 45)
    # No gap moved and no answered cell became one: the mechanism moves values that exist,
    # so the missingness is exactly the missingness it was handed.
    expect_identical(is.na(out$responses), is.na(x), label = paste("preserve", preserve))
    expect_true(same_marginals(x, out$responses))
  }
})

test_that("the permutation is item-anchored, so a layout is inert at full extent", {
  items <- mech_items(p = 12L, scales = 3L)
  x <- mech_matrix(n = 80L)
  run <- function(rule) {
    cier_contaminate(x, items, prevalence = 0.4, mechanism = "permute", extent = "full",
                     order = list(rule = rule, per = "sample"), seed = 46)
  }
  blocked <- run("blocked")
  rotated <- run("rotate")
  # The premise first: two rules that laid the battery out the same way would agree for a
  # reason that has nothing to do with the mechanism.
  expect_false(identical(blocked$order$position, rotated$order$position))
  expect_identical(blocked$responses, rotated$responses)
})

# ---- a mixture the caller decides --------------------------------------------

test_that("a caller's mixture draws its members in the shares its weights name", {
  members <- c("staircase", "adjacent_mid", "random")
  weights <- c(0.6, 0.3, 0.1)
  spec <- check_mixture(list(members = members, weights = weights), NULL, "mixture",
                        10L, rlang::current_env())
  n_draws <- 200000L
  drawn <- withr::with_seed(47L, contaminate_draw_mixture("mixture", n_draws, spec))
  realised <- as.numeric(table(drawn)[spec$members]) / n_draws
  band <- 3 * sqrt(spec$weights * (1 - spec$weights) / n_draws)
  expect_true(all(abs(realised - spec$weights) < band))
  # THE WEIGHTS KEY THE STREAM AS WRITTEN. A rescaled vector divides the careless set the
  # same way, because sample.int() normalises, but it is a different key and so a different
  # draw. Keyed on the shares instead, most scale factors would agree and a few would not --
  # 7 * c(0.1, 0.2) normalises a bit away from c(0.1, 0.2) -- which is a rule that holds by
  # seed. Here the caller keeps one weight vector and gets their data back.
  scaled <- check_mixture(list(members = members, weights = 7 * weights), NULL, "mixture",
                          10L, rlang::current_env())
  expect_equal(scaled$weights, 7 * spec$weights)
  expect_false(identical(scaled$id, spec$id))
  # An assignment over the same members is a different spec again, so it takes its own key
  # rather than borrowing the weight-free mixture's.
  assigned <- check_mixture(NULL, rep(members, length.out = 12L), "mixture", 12L,
                            rlang::current_env())
  expect_false(identical(assigned$id, contaminate_mixture_id(spec$members)))
})

test_that("two spellings of one mixture are one mixture", {
  items <- mech_items()
  x <- mech_matrix(n = 120L)
  plant <- function(members, weights) {
    cier_contaminate(x, items, prevalence = 0.5, mechanism = "mixture",
                     mixture = list(members = members, weights = weights),
                     extent = "full", seed = 48)
  }
  a <- plant(c("straightline_uniform", "random", "staircase"), c(0.5, 0.3, 0.2))
  b <- plant(c("staircase", "straightline_uniform", "random"), c(0.2, 0.5, 0.3))
  expect_identical(a$responses, b$responses)
  expect_identical(contamination_truth(a)$applied_by, contamination_truth(b)$applied_by)
  # And a different mixture is a different mixture: the id is the members and the weights,
  # so it separates two mixtures that share a member list.
  c_out <- plant(c("straightline_uniform", "random", "staircase"), c(0.2, 0.3, 0.5))
  expect_false(identical(contamination_truth(a)$applied_by,
                         contamination_truth(c_out)$applied_by))
})

test_that("a caller's mixture keys its own substream and moves no other arm's draws", {
  items <- mech_items()
  x <- mech_matrix(n = 120L)
  lone <- cier_contaminate(x, items, prevalence = 0.5, mechanism = "random",
                           extent = "full", seed = 49)
  crossed <- cier_contaminate(x, items, prevalence = 0.5,
                              mechanism = c("random", "mixture"),
                              mixture = list(members = c("random", "staircase")),
                              extent = "full", seed = 49)
  expect_identical(crossed$arms[["random/full/columns"]]$responses, lone$responses)
})

test_that("an assignment names each respondent's mechanism and draws nothing", {
  items <- mech_items()
  n <- 120L
  x <- mech_matrix(n = n)
  assignment <- rep(c("staircase", "adjacent_mid", "random"), length.out = n)
  plant <- function(prevalence) {
    cier_contaminate(x, items, prevalence = prevalence, mechanism = "mixture",
                     assignment = assignment, extent = "full", seed = 50)
  }
  out <- plant(1)
  truth <- contamination_truth(out)
  expect_identical(unname(truth$applied_by[, 1L]), assignment)
  # INDEXED BY ROW, not by a rank in the careless set: a respondent careless at two
  # prevalences shows the same behaviour in both.
  fewer <- contamination_truth(plant(0.25))
  rows <- which(fewer$careless)
  expect_identical(unname(fewer$applied_by[rows, 1L]), assignment[rows])
})

test_that("a caller's mixture is refused before any draw when a member cannot be written", {
  # The members reach the same up-front check the registered mixtures reach, so a factorial
  # fails on its arguments rather than halfway through an arm.
  items <- mech_items()
  x <- mech_matrix()
  expect_error(
    cier_contaminate(x, items, mechanism = "mixture",
                     mixture = list(members = c("random", "donor"))),
    class = "cier_error_donor"
  )
  wide <- data.frame(scale = rep(c("A", "B"), each = 6L), max = rep(c(4L, 7L), each = 6L))
  expect_error(
    cier_contaminate(mech_matrix(p = 12L, k = 4L), wide, prevalence = 0,
                     mechanism = "mixture",
                     mixture = list(members = c("random", "markov"))),
    class = "cier_error_mixed_lattice"
  )
  expect_error(
    cier_contaminate(x, items, mechanism = "mixture",
                     assignment = rep("donor", nrow(x))),
    class = "cier_error_donor"
  )
})

test_that("a caller's mixture refuses the readings that would silently pick one", {
  items <- mech_items()
  x <- mech_matrix()
  members <- list(members = c("random", "staircase"))
  # Neither reading given, both given, and a mixture nobody plants.
  expect_error(cier_contaminate(x, items, mechanism = "mixture"),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, mechanism = "mixture", mixture = members,
                                assignment = rep("random", nrow(x))),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, mechanism = "random", mixture = members),
               class = "cier_error_input")
  # A mixture cannot hold a mixture: the member is what gets resolved, so there would be
  # nothing left to resolve.
  expect_error(cier_contaminate(x, items, mechanism = "mixture",
                                mixture = list(members = c("random", "mixed"))),
               class = "cier_error_input")
  # A mixture of one is that mechanism, and a weight vector must be usable as shares.
  expect_error(cier_contaminate(x, items, mechanism = "mixture",
                                mixture = list(members = "random")),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, mechanism = "mixture",
                                mixture = list(members = c("random", "staircase"),
                                               weights = c(0, 0))),
               class = "cier_error_input")
  # An assignment is a per-respondent fact, so it is one value per row of `responses`, and
  # a respondent with no mechanism named is not one of them. A vector of the right length
  # that is a factor, or that carries a gap, must not be refused for its LENGTH -- that
  # message names the one thing about it that is right.
  expect_error(cier_contaminate(x, items, mechanism = "mixture",
                                assignment = rep("random", nrow(x) - 1L)),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, mechanism = "mixture",
                                assignment = factor(rep("random", nrow(x)))),
               class = "cier_error_input")
  # A MATRIX carries n cells in any shape at all, and it passes both a character test and a
  # length test -- so taken on those two alone it would be read down its columns and hand
  # every respondent somebody else's mechanism.
  expect_error(cier_contaminate(x, items, mechanism = "mixture",
                                assignment = matrix(rep(c("random", "staircase"),
                                                        each = nrow(x) %/% 2L),
                                                    nrow(x) %/% 2L, 2L)),
               class = "cier_error_input")
  expect_error(cier_contaminate(x, items, mechanism = "mixture",
                                assignment = replace(rep("random", nrow(x)), 2L, NA)),
               class = "cier_error_input")
  # And a mixture's parameters are its definition, so it takes no knobs.
  expect_error(cier_contaminate(x, items, mechanism = "mixture", mixture = members,
                                mechanism_params = list(mixture = list(step = 2L))),
               class = "cier_error_input")
})

# ---- same-person substitution ------------------------------------------------

test_that("donor substitution takes each respondent's own values from the second matrix", {
  items <- mech_items()
  x <- mech_matrix(seed = 24L)
  donor <- mech_matrix(seed = 25L)
  out <- cier_contaminate(x, items, prevalence = 0.5, mechanism = "donor",
                          extent = "sustained", donor = donor, seed = 15)
  truth <- contamination_truth(out)
  expect_true(any(truth$applied))
  # Every applied cell is that respondent's OWN donor value -- row i in both matrices is the
  # same person, which is what makes the changed cells damage rather than between-person
  # variation.
  expect_identical(out$responses[truth$applied], donor[truth$applied])
  expect_identical(out$responses[!truth$applied], x[!truth$applied])
  expect_identical(truth$rows$source, "donor")
  expect_true(truth$rows$aligned)
})

test_that("the container records a substitution only where one happened", {
  items <- mech_items()
  x <- mech_matrix(seed = 24L)
  donor <- mech_matrix(seed = 25L)
  # A donor that no mechanism reaches is not a substitution, and saying it was would put a
  # between-person question mark over a matrix nobody substituted into.
  out <- cier_contaminate(x, items, prevalence = 0.5, mechanism = "random",
                          donor = donor, seed = 15)
  expect_identical(contamination_truth(out)$rows$source, "self")
  # Response categories are whole, so a donor stored as doubles is substituted as the
  # integers it holds -- otherwise the whole matrix widens and restoring the changed cells
  # no longer reproduces the clean copy.
  storage.mode(donor) <- "double"
  substituted <- cier_contaminate(x, items, prevalence = 0.5, mechanism = "donor",
                                  extent = "sustained", donor = donor, seed = 15)
  truth <- contamination_truth(substituted)
  expect_identical(storage.mode(substituted$responses), "integer")
  restored <- substituted$responses
  restored[truth$changed] <- truth$clean[truth$changed]
  expect_identical(restored, truth$clean)
})

test_that("a donor that is not the same respondents in the same order is refused", {
  items <- mech_items()
  x <- mech_matrix()
  expect_error(cier_contaminate(x, items, mechanism = "donor", seed = 16),
               class = "cier_error_donor")
  expect_error(
    cier_contaminate(x, items, mechanism = "donor", donor = mech_matrix(n = 39L),
                     seed = 16),
    class = "cier_error_donor"
  )
  # Row names are an identifier where they exist, so they are held to.
  named_x <- x
  named_donor <- mech_matrix(seed = 26L)
  rownames(named_x) <- paste0("id", seq_len(nrow(x)))
  rownames(named_donor) <- rev(rownames(named_x))
  expect_error(
    cier_contaminate(named_x, items, mechanism = "donor", donor = named_donor, seed = 16),
    class = "cier_error_donor"
  )
  rownames(named_donor) <- rownames(named_x)
  expect_no_error(cier_contaminate(named_x, items, mechanism = "donor",
                                   donor = named_donor, seed = 16))
})

# ---- the presented sequence --------------------------------------------------

test_that("a walking mechanism steps along the presented sequence, not the column order", {
  # Non-scored slots inside the administered sequence are answered too, so the walk moves on
  # while this battery's columns do not: an alternation resumes out of phase, and reading the
  # column index instead would silently deny that.
  items <- mech_items(p = 4L, scales = 1L)
  x <- matrix(1L, 4L, 4L)
  gapped <- matrix(c(1L, 3L, 5L, 7L), 4L, 4L, byrow = TRUE)     # every other slot scored
  contiguous <- matrix(c(1L, 2L, 3L, 4L), 4L, 4L, byrow = TRUE)
  walk <- function(position) {
    out <- cier_contaminate(x, items, prevalence = 1, mechanism = "alternating",
                            extent = "full",
                            order = list(position = position, length = 8L), seed = 17)
    as.integer(out$responses[1L, ])
  }
  expect_identical(walk(contiguous), c(5L, 1L, 5L, 1L))
  # A column nobody recorded a position for takes the steps AFTER the last recorded one: it
  # was answered, and the only thing not known is where in the sequence.
  unrecorded <- matrix(c(1L, 2L, NA, NA), 4L, 4L, byrow = TRUE)
  expect_identical(walk(unrecorded), c(5L, 1L, 5L, 1L))
  # Two administered slots per scored item, so the endpoint seesaw is back at the same
  # endpoint every time a scored item comes round: the same walk, sampled every other step.
  expect_identical(walk(gapped), c(5L, 5L, 5L, 5L))
})

test_that("a chain and a toggle step along the presented sequence too", {
  # The two producers that used to read the block's column order rather than each cell's
  # step. They agree with the column index only where the run covers consecutive slots, and
  # a battery scoring every other administered slot is where the two come apart.
  items <- mech_items(p = 4L, scales = 1L)
  x <- matrix(1L, 4L, 4L)
  gapped <- matrix(c(1L, 3L, 5L, 7L), 4L, 4L, byrow = TRUE)
  contiguous <- matrix(c(1L, 2L, 3L, 4L), 4L, 4L, byrow = TRUE)
  walk <- function(position, mechanism, params) {
    out <- cier_contaminate(x, items, prevalence = 1, mechanism = mechanism,
                            mechanism_params = params, extent = "full",
                            order = list(position = position, length = 8L), seed = 19)
    as.integer(out$responses[1L, ])
  }
  # A chain that always advances one state: the state at step t is (t mod 5) + 1, so the
  # scored items read off the steps they actually sat at.
  ramp <- list(markov = list(transition = diag(5L)[c(2:5, 1L), ],
                             initial = c(1, 0, 0, 0, 0)))
  expect_identical(walk(contiguous, "markov", ramp), 1:4)
  expect_identical(walk(gapped, "markov", ramp), c(1L, 3L, 5L, 2L))
  # A toggle that fires at every step: the mirrored response at every second one. Two slots
  # per scored item puts every scored item back on the same side of the mirror.
  toggle <- list(straightline = list(q = 0, switch_prob = 1))
  expect_identical(walk(contiguous, "straightline", toggle), c(1L, 5L, 1L, 5L))
  expect_identical(walk(gapped, "straightline", toggle), rep(1L, 4L))
})
