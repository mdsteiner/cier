# The four properties whose violation leaves every other test in the suite green and
# every number a reader takes from the contamination verb wrong. Each is named by what it
# asserts.

# A small keyed battery with a scale map, enough columns for a sustained run to land
# inside one scale and outside another, and enough blocks for the consistency family to
# score without warning.
contract_items <- function() {
  data.frame(scale = rep(c("A", "B", "C"), each = 4L), max = 5L,
             reverse_keyed = rep(c(FALSE, TRUE), 6L))
}

contract_matrix <- function(n = 24L, k = 12L, seed = 11L) {
  withr::with_seed(seed, matrix(sample.int(5L, n * k, replace = TRUE), n, k))
}

# One order per respondent, with the two kinds of gap the coverage rule tells apart:
# `partial` leaves some rows short of the sample AND one column nobody records at all.
contract_order <- function(k = 12L, n = 24L, partial = FALSE) {
  position <- withr::with_seed(3L, t(replicate(n, sample.int(k))))
  if (!partial) {
    return(position)
  }
  position[1:4, 5:8] <- NA_integer_          # a programme exporting only some positions
  position[, 11L] <- NA_integer_             # a column nobody records at all
  position
}

# The same respondents on a second occasion, for the one mechanism that substitutes rather
# than writes. Row i is the same person in both, which is the contract `donor` carries.
contract_donor <- function(n = 24L, k = 12L) {
  contract_matrix(n, k, seed = 12L)
}

# ---- restoration identity ----------------------------------------------------

test_that("restoration identity: restoring the changed cells reproduces the clean copy", {
  for (mechanism in contaminate_mechanisms()) {
    out <- cier_contaminate(contract_matrix(), contract_items(), prevalence = 0.5,
                            mechanism = mechanism, mixture = sweep_mixture(mechanism),
                            extent = "sustained", donor = contract_donor(), seed = 4)
    truth <- contamination_truth(out)
    restored <- out$responses
    restored[truth$changed] <- truth$clean[truth$changed]
    expect_identical(restored, truth$clean)
  }
})

test_that("restoration identity holds under a per-respondent order with gaps", {
  # BOTH KINDS OF GAP, because a complete mask is the one case where the identity comes
  # free: gather-then-scatter is invertible there whatever the implementation does with the
  # slots nobody claims, so a complete-mask test passes on an implementation that closes
  # them -- and closing them plants a run across cells no respondent was shown.
  x <- contract_matrix()
  out <- cier_contaminate(x, contract_items(), prevalence = 0.5,
                          mechanism = "diagonal", extent = "sustained",
                          order = contract_order(partial = TRUE),
                          unrecorded_rows = "exclude", seed = 5)
  truth <- contamination_truth(out)
  expect_false(truth$complete)
  restored <- out$responses
  restored[truth$changed] <- truth$clean[truth$changed]
  expect_identical(restored, truth$clean)
  # Non-vacuous, and the two gaps behave differently: the unrecorded ROWS are excluded from
  # selection, while the uncovered COLUMN is a gap everyone shares and is simply never
  # planted in. Both leave cells the trip must not silently repair.
  expect_gt(sum(truth$changed), 0L)
  expect_false(any(truth$applied[, 11L]))
  expect_false(any(truth$careless[1:4]))
})

test_that("restoration identity fails on a responses matrix routed through the sequence", {
  # Mutation: return the contaminated data as the presented matrix gathered back, which is
  # what an implementation that planted in presented space and never scattered home would
  # hand back. It is an IDENTITY under complete coverage -- asserted here, because that is
  # why a complete-mask test cannot see it -- and it drops the uncovered cells under
  # partial coverage, so restoring the changed ones no longer reproduces the clean copy.
  plant <- function(position) {
    cier_contaminate(contract_matrix(), contract_items(), prevalence = 0.5,
                     mechanism = "random", extent = "sustained", order = position,
                     unrecorded_rows = "exclude", seed = 5)
  }
  round_trip <- plant(contract_order())
  expect_identical(order_gathered(round_trip$responses, round_trip$order),
                   round_trip$responses)

  out <- plant(contract_order(partial = TRUE))
  truth <- contamination_truth(out)
  mutant <- order_gathered(out$responses, out$order)
  mutant[truth$changed] <- truth$clean[truth$changed]
  expect_false(identical(mutant, truth$clean))
})

test_that("restoration identity holds on a matrix carrying missing responses", {
  # BOTH READINGS OF A PRE-EXISTING GAP, because they put the identity under different
  # pressure: preserved, a gap must stay out of the changed mask AND stay missing in the
  # responses; overwritten, `missing -> value` must be IN the changed mask, so restoring it
  # has to put an NA back into an otherwise complete matrix.
  x <- contract_matrix()
  x[cbind(1:6, 3:8)] <- NA_integer_
  for (preserve in c(TRUE, FALSE)) {
    out <- cier_contaminate(x, contract_items(), prevalence = 0.5,
                            mechanism = "random", extent = "sustained",
                            preserve_missing = preserve, seed = 6)
    truth <- contamination_truth(out)
    restored <- out$responses
    restored[truth$changed] <- truth$clean[truth$changed]
    expect_identical(restored, truth$clean)
    # Non-vacuous, and the applied mask is wider than the changed one either way.
    expect_gt(sum(truth$changed), 0L)
    expect_true(sum(truth$applied) >= sum(truth$changed))
  }
})

# Mutants: each flips exactly one line of the bookkeeping and must fail the identity.
test_that("restoration identity fails when the changed mask is narrowed", {
  out <- cier_contaminate(contract_matrix(), contract_items(), prevalence = 0.5,
                          mechanism = "straightline", extent = "sustained", seed = 4)
  truth <- contamination_truth(out)
  mutant <- truth$changed
  mutant[which(mutant)[[1L]]] <- FALSE       # mutant: one changed cell not recorded
  restored <- out$responses
  restored[mutant] <- truth$clean[mutant]
  expect_false(identical(restored, truth$clean))
})

# ---- raw before keying -------------------------------------------------------

test_that("raw before keying: contamination does not depend on the declared keying", {
  x <- contract_matrix()
  forward <- data.frame(scale = rep(c("A", "B"), each = 6L), max = 5L,
                        reverse_keyed = rep(FALSE, 12L))
  keyed <- cier_contaminate(x, contract_items(), prevalence = 0.5,
                            mechanism = "straightline", extent = "sustained", seed = 8)
  unkeyed <- cier_contaminate(x, forward, prevalence = 0.5,
                              mechanism = "straightline", extent = "sustained", seed = 8)
  expect_identical(keyed$responses, unkeyed$responses)
  expect_identical(contamination_truth(keyed)$applied,
                   contamination_truth(unkeyed)$applied)
})

test_that("raw before keying: a straightliner is constant raw and not constant keyed", {
  items <- contract_items()
  # Pinned off the midpoint, which reflects onto itself and would make the test pass
  # whichever matrix the mechanism had been handed.
  knobs <- list(straightline = list(anchor = "value", value = 2L))
  out <- cier_contaminate(contract_matrix(), items, prevalence = 1,
                          mechanism = "straightline", extent = "full",
                          mechanism_params = knobs, seed = 9)
  row <- out$responses[1L, ]
  expect_length(unique(row), 1L)
  # Reflecting the reverse-keyed items is what would have hidden the pattern: had
  # contamination run on the keyed matrix, the raw row would vary and the keyed row
  # would be the constant one.
  reflected <- ifelse(items$reverse_keyed, (1L + items$max) - row, row)
  expect_gt(length(unique(reflected)), 1L)
})

test_that("raw before keying fails when the mechanism is handed reflected values", {
  items <- contract_items()
  knobs <- list(straightline = list(anchor = "value", value = 2L))
  out <- cier_contaminate(contract_matrix(), items, prevalence = 1,
                          mechanism = "straightline", extent = "full",
                          mechanism_params = knobs, seed = 9)
  # mutant: contaminate the keyed matrix instead of the raw one.
  mutant <- out$responses
  mutant[, items$reverse_keyed] <- (1L + items$max) - mutant[, items$reverse_keyed]
  expect_gt(length(unique(mutant[1L, ])), 1L)
})

# ---- no truth leakage --------------------------------------------------------

test_that("no truth leakage: the scoring handoff carries nothing derived from truth", {
  out <- cier_contaminate(contract_matrix(), contract_items(), prevalence = 0.5,
                          mechanism = "random", extent = "sustained", seed = 12)
  truth <- contamination_truth(out)
  handoff <- list(out$responses, out$order, out$items)
  objects <- list(truth, truth$clean, truth$applied, truth$changed, truth$applied_by,
                  truth$careless, truth$onset, truth$e_person, truth$e_scale,
                  truth$damage, truth$selection, truth$selected, truth$digest)
  for (object in objects) {
    expect_false(reaches_object(handoff, object))
  }
  # The administration order is deliberately on both halves: it is a design fact the
  # analyst knows, and the workflow needs it. What must not survive is the LOST pass,
  # asserted below.
  expect_identical(out$order, truth$order)
})

test_that("no truth leakage: an unplanted replicate hands on nothing but its own input", {
  # The clean layer of a design plants nothing, so the contaminated copy IS the clean one
  # and the handoff shares that object. It carries no truth -- it is the caller's own
  # matrix -- but every OTHER truth object must still be out of reach, which is what would
  # break first if the clean copy ever started carrying more than the responses.
  x <- contract_matrix()
  out <- cier_contaminate(x, contract_items(), prevalence = 0, mechanism = "random",
                          extent = "sustained", seed = 16)
  truth <- contamination_truth(out)
  expect_identical(out$responses, x)
  handoff <- list(out$responses, out$order, out$items)
  objects <- list(truth, truth$applied, truth$changed, truth$applied_by, truth$careless,
                  truth$onset, truth$e_person, truth$e_scale, truth$damage,
                  truth$selection, truth$selected, truth$digest)
  for (object in objects) {
    expect_false(reaches_object(handoff, object))
  }
})

test_that("no truth leakage: scores are bit-identical with and without the container", {
  out <- cier_contaminate(contract_matrix(), contract_items(), prevalence = 0.5,
                          mechanism = "straightline", extent = "sustained", seed = 13)
  methods <- c("cier_longstring", "cier_irv", "cier_even_odd")
  with_truth <- cier_score(out$responses, out$items, methods = methods)
  stripped <- out
  stripped$truth <- NULL
  without_truth <- cier_score(stripped$responses, stripped$items, methods = methods)
  expect_identical(with_truth$value, without_truth$value)
})

test_that("no truth leakage: a truth consumer fails loudly when the container is gone", {
  out <- cier_contaminate(contract_matrix(), contract_items(), prevalence = 0.5,
                          mechanism = "random", seed = 14)
  stripped <- out
  stripped$truth <- NULL
  expect_error(contamination_truth(stripped), class = "cier_error_no_truth")
  expect_error(contamination_truth(out$responses), class = "cier_error_no_truth")
  # mutant: a consumer that shrugs and returns NULL would pass an is.null() check
  # instead of raising, so assert the raise rather than the absence.
  expect_s3_class(contamination_truth(out), "cier_truth")
})

test_that("no truth leakage: the planting order is unreachable from a lost-order pass", {
  x <- contract_matrix()
  position <- withr::with_seed(2L, t(replicate(nrow(x), sample.int(ncol(x)))))
  out <- cier_contaminate(x, contract_items(), prevalence = 0.5,
                          mechanism = "alternating", extent = "sustained",
                          order = position, seed = 15)
  prepared <- suppressMessages(cier_prepare(out$responses, out$items, order = "lost"))
  expect_identical(prepared$order$mode, "lost")
  expect_null(prepared$order$position)
  expect_false(reaches_object(list(prepared), contamination_truth(out)$order))
  # Nothing in the lost-order pass recovers the extents, which is the point of keeping the
  # planting order on the container.
  expect_error(order_presented(out$responses, prepared$order),
               class = "cier_error_order_lost")
})

test_that("no truth leakage: one replicate scored twice keeps the order out of the second", {
  # The two passes an analysis makes over one replicate -- once with the administration
  # order recovered, once with it lost -- must differ ONLY in what the analyst was given.
  # The lost pass cannot reach the sequence the contaminator planted against, so the
  # sequence family withdraws with a reason rather than scoring the stored column order,
  # and neither pass reaches any truth object.
  x <- contract_matrix()
  position <- withr::with_seed(2L, t(replicate(nrow(x), sample.int(ncol(x)))))
  out <- cier_contaminate(x, contract_items(), prevalence = 0.5,
                          mechanism = "alternating", extent = "sustained",
                          order = position, seed = 15)
  truth <- contamination_truth(out)
  sequence_family <- c("cier_longstring", "cier_autocorrelation", "cier_lazr")
  methods <- c(sequence_family, "cier_irv", "cier_mahalanobis")
  score <- function(order) {
    prepared <- suppressMessages(cier_prepare(out$responses, out$items, order = order))
    suppressWarnings(cier_score(prepared, methods = methods))
  }
  recovered <- score(out$order)
  lost <- score("lost")
  for (m in sequence_family) {
    expect_gt(sum(!is.na(recovered$value[, m])), 0L, label = m)
    expect_true(all(is.na(lost$value[, m])), label = m)
    expect_false(anyNA(lost$reason[, m]), label = m)
  }
  # The order-free half of the panel is unaffected, so the withdrawal above is the sequence
  # family losing its input rather than the lost pass failing wholesale.
  expect_identical(lost$value[, "cier_irv"], recovered$value[, "cier_irv"])
  for (record in list(recovered, lost)) {
    expect_false(reaches_object(list(record), truth))
    expect_false(reaches_object(list(record), truth$order))
    expect_false(reaches_object(list(record), truth$applied))
    expect_false(reaches_object(list(record), truth$clean))
  }
})

# ---- one respondent, one draw ------------------------------------------------

# A larger sample, so a 5% prevalence still selects several respondents and a shared
# careless set is big enough to compare on.
pairing_matrix <- function(n = 80L) {
  contract_matrix(n = n, k = 12L, seed = 21L)
}

pairing_layouts <- function() {
  list(fixed = NULL,
       block_randomized = list(rule = "permute", per = "respondent",
                               blocks = contract_items()$scale),
       item_randomized = list(rule = "permute", per = "respondent"))
}

# The mechanisms carrying a per-respondent parameter the run's opening value shows, plus the
# one that carries none. `seesaw` is here because its parameter is drawn in the mechanism
# registry rather than in the producer, which is a second place the per-respondent rule can
# be broken.
pairing_mechanisms <- c("straightline_uniform", "alternating", "seesaw", "staircase")

# The mixture is crossed in beside them, because WHICH BEHAVIOUR a respondent was given is a
# per-respondent draw as much as a straightliner's category is.
pairing_arms <- c(pairing_mechanisms, "mixed_family")

# A mixture respondent's own parameter is the member they were given, and it is read off the
# container rather than off the opening value: a member may be item-anchored, and then the
# value the run opens on moves with the arm even where the draw does not.
pairing_member <- function(out, arm) {
  applied_by <- contamination_truth(out)$arms[[arm]]$applied_by
  apply(applied_by, 1L, function(row) {
    given <- unique(row[!is.na(row)])
    if (length(given) == 1L) given else NA_character_
  })
}

test_that("one respondent's onset and parameter survive the extent they are planted at", {
  out <- suppressMessages(cier_contaminate(
    pairing_matrix(), contract_items(), prevalence = 0.2,
    mechanism = pairing_arms, extent = contaminate_extents(), seed = 41
  ))
  careless <- which(contamination_truth(out)$careless)
  expect_gt(length(careless), 5L)
  for (mechanism in pairing_mechanisms) {
    arms <- paste0(mechanism, "/", contaminate_extents(), "/columns")
    openings <- lapply(arms, run_opening, out = out)
    expect_identical(openings[[1L]][careless], openings[[2L]][careless],
                     label = mechanism)
  }
  members <- lapply(paste0("mixed_family/", contaminate_extents(), "/columns"),
                    pairing_member, out = out)
  expect_identical(members[[1L]][careless], members[[2L]][careless])
  expect_gt(length(unique(members[[1L]][careless])), 1L)   # the mixture did mix
  # Not vacuous: the two arms do plant different cells, and the parameter does vary
  # between respondents wherever the mechanism has one.
  full <- contamination_truth(out)$arms[["alternating/full/columns"]]$applied
  sustained <- contamination_truth(out)$arms[["alternating/sustained/columns"]]$applied
  expect_false(identical(full, sustained))
  expect_length(unique(run_opening(out, "alternating/full/columns")[careless]), 2L)
  # The staircase restarts at the bottom category at the onset, so it carries no
  # respondent-level phase to share -- and every run opens the same way in consequence.
  expect_identical(unique(run_opening(out, "staircase/full/columns")[careless]), 1L)
})

test_that("one respondent's onset and parameter survive the layout they are shown", {
  out <- suppressMessages(cier_contaminate(
    pairing_matrix(), contract_items(), prevalence = 0.2,
    mechanism = pairing_arms, extent = "sustained",
    order = pairing_layouts(), seed = 42
  ))
  truth <- contamination_truth(out)
  careless <- which(truth$careless)
  layouts <- names(pairing_layouts())
  for (mechanism in pairing_mechanisms) {
    openings <- lapply(paste0(mechanism, "/sustained/", layouts), run_opening, out = out)
    expect_length(unique(lapply(openings, `[`, careless)), 1L)
  }
  members <- lapply(paste0("mixed_family/sustained/", layouts), pairing_member, out = out)
  expect_length(unique(lapply(members, `[`, careless)), 1L)
  expect_gt(length(unique(members[[1L]][careless])), 1L)
  # Not vacuous: the run landed on different items in each layout.
  applied <- lapply(truth$arms[grepl("^alternating/", names(truth$arms))], `[[`, "applied")
  expect_length(unique(applied), 3L)
})

test_that("one respondent's onset and parameter survive the prevalence they were drawn at", {
  runs <- lapply(c(0.05, 0.10, 0.20), function(prevalence) {
    suppressMessages(cier_contaminate(
      pairing_matrix(), contract_items(), prevalence = prevalence,
      mechanism = pairing_arms, extent = "sustained", seed = 43
    ))
  })
  sets <- lapply(runs, function(out) which(contamination_truth(out)$careless))
  expect_true(all(sets[[1L]] %in% sets[[2L]]) && all(sets[[2L]] %in% sets[[3L]]))
  # Not vacuous: three prevalences drew three different careless sets, so the nesting above
  # is a nesting rather than an identity and the sharing below is asserted across it.
  expect_identical(lengths(sets), c(4L, 8L, 16L))
  shared <- sets[[1L]]
  onsets <- lapply(runs, function(out) contamination_truth(out)$onset[shared])
  expect_length(unique(onsets), 1L)
  for (mechanism in pairing_arms) {
    arm <- paste0(mechanism, "/sustained/columns")
    # The whole planted run, not only what it opens on.
    planted <- lapply(runs, function(out) out$arms[[arm]]$responses[shared, ])
    expect_length(unique(planted), 1L)
  }
  members <- lapply(runs, pairing_member, arm = "mixed_family/sustained/columns")
  expect_length(unique(lapply(members, `[`, shared)), 1L)
})

test_that("one respondent's onset and parameter survive the weighting that selected them", {
  # THE ONE NO IN-CALL MECHANISM CAN DELIVER. A selection weighting is not an arm -- both
  # link signs and the unweighted draw are three separate calls -- so the sharing has to
  # come from the seed and the respondent alone.
  anchor <- withr::with_seed(5L, stats::rnorm(80L))
  runs <- lapply(c(0, log(2), -log(2)), function(link) {
    suppressMessages(cier_contaminate(
      pairing_matrix(), contract_items(), prevalence = 0.3,
      mechanism = pairing_arms, extent = "sustained",
      anchor = anchor, link = link, seed = 44
    ))
  })
  sets <- lapply(runs, function(out) which(contamination_truth(out)$careless))
  shared <- Reduce(intersect, sets)
  expect_gt(length(shared), 2L)
  # The weighting did move who was drawn, in both directions.
  expect_length(unique(sets), 3L)
  biserial <- vapply(runs, function(out) {
    contamination_truth(out)$selection$point_biserial
  }, numeric(1L))
  expect_gt(biserial[[2L]], biserial[[3L]])
  onsets <- lapply(runs, function(out) contamination_truth(out)$onset[shared])
  expect_length(unique(onsets), 1L)
  for (mechanism in pairing_arms) {
    arm <- paste0(mechanism, "/sustained/columns")
    planted <- lapply(runs, function(out) out$arms[[arm]]$responses[shared, ])
    expect_length(unique(planted), 1L)
  }
  members <- lapply(runs, pairing_member, arm = "mixed_family/sustained/columns")
  expect_length(unique(lapply(members, `[`, shared)), 1L)
})
