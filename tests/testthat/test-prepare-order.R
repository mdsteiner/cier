# Tests for the administration-order layer -- the cier_order a cier_data carries, the
# matrix it derives, and the two layout statistics it reports.
#
# Trust model. Three things are asserted and they are different in kind. (1) THE CONTRACT:
# what a recorded order may look like is settled by data that exists, so the tests are the
# three relaxations a permutation-of-1:k contract would refuse -- NA cells, uncovered
# columns, and a position past k. (2) THE DERIVATION, against ref-design-record.R, which
# builds the presented matrix by searching each slot for the item that claimed it and takes
# E[e_s] by averaging over every onset rather than in closed form. (3) THE INVARIANTS that
# cannot be read off either: a shared order and the mask spelling it out must score
# identically, no respondent's result may move because another respondent's order changed,
# and the reference points the interleaving figure is printed against must be exact.

source(test_path("..", "reference", "ref-design-record.R"))

# 20 five-point items in four blocked scales -- small enough that a presented sequence can
# be read by eye and wide enough for the run structure to have somewhere to go.
ord_items <- function(k = 20L, scales = 4L) {
  data.frame(scale = rep(LETTERS[seq_len(scales)], each = k / scales),
             reverse_keyed = rep(c(FALSE, TRUE), length.out = k), max = 5L,
             stringsAsFactors = FALSE)
}

ord_responses <- function(n = 40L, k = 20L) {
  m <- as.matrix(bfi_careless[seq_len(n), seq_len(k)])
  storage.mode(m) <- "double"
  m
}

ord_labels <- function(scales, k) {
  labels <- integer(k)
  for (i in seq_along(scales)) labels[scales[[i]]] <- i
  labels
}

# ---- the contract ------------------------------------------------------------

test_that("a recorded order need not be a permutation of 1:k", {
  # The contract three real relaxations force. A permutation-of-1:k rule is a typed error on
  # every recorded order the archived corpus holds, so each of the three must be accepted
  # and each must be REPORTED rather than silently absorbed.
  responses <- ord_responses()
  items <- ord_items()
  # (1) Whole columns nobody records: one shorter sequence, the same one for everybody.
  mask <- matrix(rep(seq_len(20L), each = 40L), 40L, 20L)
  mask[, c(5L, 6L)] <- NA
  prepared <- cier_prepare(responses, items, order = mask)
  expect_identical(prepared$order$coverage$columns, 18L)
  expect_identical(prepared$order$provenance, "partial")
  expect_true(all(prepared$order$coverage$by_row == 18L))
  # (2) A cell nobody records for ONE respondent: that respondent is short, nobody else is.
  holed <- mask
  holed[1:3, 7L] <- NA
  prepared <- cier_prepare(responses, items, order = holed)
  expect_identical(prepared$order$coverage$by_row[1:4], c(17L, 17L, 17L, 18L))
  # (3) A position past k, where an item was administered and never exported. L grows with
  # it, and the slots no column claims are reported rather than closed up.
  wide <- seq_len(20L)
  wide[c(9L, 15L)] <- c(22L, 25L)
  prepared <- cier_prepare(responses, items, order = wide)
  expect_identical(prepared$order$length, 25L)
  expect_identical(ncol(order_presented(prepared$raw, prepared$order)), 25L)
  # "partial" is about GAPS IN THE MASK and not about L: every scored column here records
  # its position, so the record is complete and must not read as an incomplete one. The
  # slots no column claims are their own line in the report.
  expect_identical(prepared$order$provenance, "recorded")
  expect_true(all(prepared$order$coverage$by_row == 20L))
})

test_that("a frame of positions is read as the positions it holds", {
  # One column per item is how a platform exports a display order, and it is the first
  # thing a data preparer has. A frame is a list, so without this it was read as a settings
  # list and refused for naming unknown order settings.
  responses <- ord_responses()
  colnames(responses) <- paste0("i", seq_len(20L))
  items <- ord_items()
  mask <- matrix(rep(rev(seq_len(20L)), each = 40L), 40L, 20L)
  frame <- as.data.frame(mask)
  # A frame is always named, and an export's own variable names identify no response column
  # -- so a full-width frame binds positionally, as the same numbers in a matrix do.
  expect_identical(cier_prepare(responses, items, order = frame)$order,
                   cier_prepare(responses, items, order = mask)$order)
  # Names that DO identify response columns are matched instead.
  named <- stats::setNames(frame[, 1:12], paste0("i", seq_len(12L)))
  expect_identical(cier_prepare(responses, items, order = named)$order$provenance,
                   "joined")
  # A column that is not a position is named, since "positions must be whole numbers"
  # cannot say which of twenty columns carried the identifier.
  strays <- frame
  strays$respondent_id <- paste0("r", seq_len(40L))
  err <- tryCatch(cier_prepare(responses, items, order = strays),
                  cier_error_input = function(e) e)
  expect_s3_class(err, "cier_error_input")
  expect_identical(cier_condition_data(err)$observed, "respondent_id")
})

test_that("an order that records nothing is a typed error, not a lost one", {
  responses <- ord_responses()
  items <- ord_items()
  bad <- list(
    all_na = rep(NA_integer_, 20L),                 # records nothing; that is `lost`
    short = seq_len(19L),                           # one position per item, or none
    zero = replace(seq_len(20L), 1L, 0L),           # positions start at 1
    fractional = seq_len(20L) + 0.5,
    repeated = replace(seq_len(20L), 2L, 1L),       # one slot cannot hold two items
    wrong_rows = matrix(1L, 39L, 20L)
  )
  for (nm in names(bad)) {
    expect_error(cier_prepare(responses, items, order = bad[[nm]]),
                 class = "cier_error_input", info = nm)
  }
  # A position past the integer range is a whole number every check above accepts, and the
  # coercion to an index would turn it into NA with a bare base warning -- an unrecorded
  # position invented out of an identifier column read as an order. Refused, and typed.
  past <- replace(seq_len(20L), 3L, 2^31 + 7)
  expect_error(expect_no_warning(cier_prepare(responses, items, order = past)),
               class = "cier_error_input")
  # A declared `length` is held to the same contract, and the two ways it can fail are told
  # apart: one that is not a whole number is not "below" anything.
  for (declared in list("nope", c(20L, 21L), 20.5, 19L)) {
    expect_error(cier_prepare(responses, items,
                              order = list(position = seq_len(20L), length = declared)),
                 class = "cier_error_input")
  }
  expect_identical(cier_prepare(responses, items,
                                order = list(position = seq_len(20L),
                                             length = 26L))$order$length, 26L)
  # And the same contract holds the `items$order` column, so a column and an argument
  # cannot be judged by two different rules.
  repeated <- items
  repeated$order <- replace(seq_len(20L), 2L, 1L)
  expect_error(cier_prepare(responses, repeated), class = "cier_error_input")
  partial <- items
  partial$order <- replace(seq_len(20L), 2L, NA_integer_)
  expect_identical(cier_prepare(responses, partial)$order$provenance, "partial")
})

test_that("a named order is matched to the response columns and padded", {
  # How a real display-order export arrives: one column per item, for the items whose
  # position was exported. Matched by name and padded, and labelled `joined` so it does not
  # read as an order recorded for every column.
  responses <- ord_responses()
  colnames(responses) <- paste0("i", seq_len(20L))
  items <- ord_items()
  export <- matrix(rep(seq_len(12L), each = 40L), 40L, 12L,
                   dimnames = list(NULL, paste0("i", seq_len(12L))))
  prepared <- cier_prepare(responses, items, order = export)
  expect_identical(prepared$order$provenance, "joined")
  expect_identical(prepared$order$coverage$columns, 12L)
  expect_true(all(is.na(prepared$order$position[, 13:20])))
  # A name that is not a response column is a typed error rather than a silent drop.
  stray <- export
  colnames(stray)[[1L]] <- "not_an_item"
  expect_error(cier_prepare(responses, items, order = stray),
               class = "cier_error_input")
  # So is a name carried twice. Both copies pick out the same column, so matching them
  # would let the later overwrite the earlier and drop the positions it carried without a
  # word -- scoring a sequence that is neither of the two supplied.
  twice <- export
  colnames(twice)[[2L]] <- "i1"
  err <- tryCatch(cier_prepare(responses, items, order = twice),
                  cier_error_input = function(e) e)
  expect_s3_class(err, "cier_error_input")
  expect_identical(cier_condition_data(err)$observed, "i1")
  # A full-width order whose names match in order is not a join, and its names do not ride
  # along: a named identity vector must still compare equal to the identity.
  named <- stats::setNames(seq_len(20L), colnames(responses))
  expect_identical(cier_prepare(responses, items, order = named)$order$position,
                   seq_len(20L))
  expect_true(cier_prepare(responses, items, order = named)$design$order_matches_columns)
})

test_that("a prepared object's own order round-trips through the argument", {
  # `$order` is a field a caller can read, so it has to be one they can hand back -- and
  # re-validated rather than trusted, because they can also edit it.
  responses <- ord_responses()
  colnames(responses) <- paste0("i", seq_len(20L))
  items <- ord_items()
  for (declared in list("fixed", "lost", rev(seq_len(20L)),
                        list(rule = "permute", per = "respondent", seed = 2L))) {
    prepared <- cier_prepare(responses, items, order = declared)
    expect_identical(cier_prepare(responses, items, order = prepared$order), prepared)
  }
  # A joined order keeps its provenance rather than being relabelled as one recorded for
  # every column, which is the whole point of the label.
  export <- matrix(rep(seq_len(12L), each = 40L), 40L, 12L,
                   dimnames = list(NULL, paste0("i", seq_len(12L))))
  joined <- cier_prepare(responses, items, order = export)
  expect_identical(cier_prepare(responses, items, order = joined$order)$order$provenance,
                   "joined")
  # An edited field is re-checked, not taken on trust.
  tampered <- joined$order
  tampered$position[1L, 1L] <- tampered$position[1L, 2L]
  expect_error(cier_prepare(responses, items, order = tampered),
               class = "cier_error_input")
})

test_that("the order argument and the items column cannot both speak", {
  responses <- ord_responses()
  ordered <- ord_items()
  ordered$order <- seq_len(20L)
  for (declared in list("fixed", "lost", seq_len(20L), list(rule = "permute"))) {
    err <- tryCatch(cier_prepare(responses, ordered, order = declared),
                    cier_error_input = function(e) e)
    expect_s3_class(err, "cier_error_input")
    expect_identical(cier_condition_data(err)$arg, "order")
  }
  # "recorded" is read off the data, never declared, and a shape that is neither a mode nor
  # positions nor a spec is refused rather than guessed at.
  expect_error(cier_prepare(responses, ord_items(), order = "recorded"),
               class = "cier_error_input")
  expect_error(cier_prepare(responses, ord_items(), order = TRUE),
               class = "cier_error_input")
})

test_that("a page cannot be read alongside an order that varies by respondent", {
  # A page is a contiguous block of COLUMNS, so under a per-respondent order every
  # respondent saw a different partition and `page_seconds` would describe none of them.
  responses <- ord_responses()
  items <- ord_items()
  spec <- list(rule = "permute", per = "respondent", seed = 1L)
  err <- tryCatch(
    cier_prepare(responses, items, order = spec,
                 page_seconds = matrix(30, 40L, 4L), items_per_page = rep(5L, 4L)),
    cier_error_input = function(e) e
  )
  expect_s3_class(err, "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "items_per_page")
  # One order shared by everybody IS one partition, so it is not refused.
  expect_s3_class(
    cier_prepare(responses, items, order = list(rule = "permute", seed = 1L),
                 page_seconds = matrix(30, 40L, 4L), items_per_page = rep(5L, 4L)),
    "cier_data"
  )
})

# ---- the presented matrix ----------------------------------------------------

test_that("the presented matrix is what the oracle finds slot by slot", {
  responses <- ord_responses()
  items <- ord_items()
  masks <- list(
    shared = rev(seq_len(20L)),
    per_row = withr::with_seed(11L, t(vapply(seq_len(40L),
                                             function(i) sample.int(20L), integer(20L)))),
    holed = local({
      m <- matrix(rep(seq_len(20L), each = 40L), 40L, 20L)
      m[, 4L] <- NA
      m[1:5, 9L] <- NA
      m
    }),
    past_k = replace(seq_len(20L), c(3L, 8L), c(23L, 24L))
  )
  for (nm in names(masks)) {
    prepared <- cier_prepare(responses, items, order = masks[[nm]])
    got <- order_presented(prepared$raw, prepared$order)
    want <- ref_presented(prepared$raw, prepared$order$position, prepared$order$length)
    expect_identical(unname(got), want, info = nm)
  }
})

test_that("the presented matrix gathers back to the responses it was scattered from", {
  # The round trip, which says the two directions read the mask the SAME way: the value
  # written into item j's slot has to be the value that comes back out for item j. What
  # fixes the orientation itself is the oracle above; what only the composition can see is
  # one leg disagreeing with the other, and the coverage half below.
  responses <- ord_responses(n = 20L, k = 12L)
  items <- ord_items(k = 12L, scales = 2L)
  mask <- withr::with_seed(3L, t(vapply(seq_len(20L), function(i) sample.int(12L),
                                        integer(12L))))
  complete <- cier_prepare(responses, items, order = mask)
  expect_identical(order_gathered(complete$raw, complete$order), complete$raw)

  # UNDER PARTIAL COVERAGE THE TRIP LOSES EXACTLY THE UNCOVERED CELLS AND NO OTHERS, which
  # is the half a complete-mask test cannot see: an implementation that closed the gaps --
  # by compacting the sequence, or by falling back on the stored column order for the rows
  # that record nothing -- reproduces the responses here and scores runs nobody was shown.
  gapped <- mask
  gapped[1:5, 3:4] <- NA_integer_             # positions this programme did not export
  gapped[, 9L] <- NA_integer_                 # a column nobody records at all
  partial <- cier_prepare(responses, items, order = gapped)
  expect_lt(partial$order$coverage$cells, 20L * 12L)
  expect_lt(partial$order$coverage$columns, 12L)
  back <- order_gathered(partial$raw, partial$order)
  uncovered <- is.na(partial$order$position)
  expect_identical(unname(is.na(back)), uncovered)
  expect_identical(back[!uncovered], partial$raw[!uncovered])
})

test_that("the round trip fails when the return leg reads the other orientation", {
  # Mutation: gather through `order()` of the positions instead of through the positions.
  # Both are permutations of 1:k, so nothing validates them apart -- and a half-flip is
  # the one order error no constructor could have caught.
  responses <- ord_responses(n = 20L, k = 12L)
  items <- ord_items(k = 12L, scales = 2L)
  mask <- withr::with_seed(3L, t(vapply(seq_len(20L), function(i) sample.int(12L),
                                        integer(12L))))
  prepared <- cier_prepare(responses, items, order = mask)
  flipped <- t(apply(mask, 1L, order))
  expect_false(identical(order_gathered(prepared$raw, prepared$order, flipped),
                         prepared$raw))
})

test_that("a fixed order hands the kernels the identical matrix, and lost aborts", {
  # A caller who declares no order must pay nothing at all: the accessor returns `$raw`
  # itself, so the matrix the kernels receive is the object they receive today.
  responses <- ord_responses()
  prepared <- cier_prepare(responses, ord_items())
  expect_identical(order_presented(prepared$raw, prepared$order), prepared$raw)
  expect_identical(order_presented(prepared$raw, prepared$order), responses)
  # And the discriminator sits in the value a consumer takes, not only in a label: a
  # consumer reading the state through `is.null(position)` cannot tell "lost" from "fixed",
  # so the accessor refuses rather than handing back the column order.
  lost <- cier_prepare(responses, ord_items(), order = "lost")
  expect_null(lost$order$position)
  err <- tryCatch(order_presented(lost$raw, lost$order),
                  cier_error_order_lost = function(e) e)
  expect_s3_class(err, "cier_error_order_lost")
  expect_s3_class(err, "cier_error_input")
})

test_that("no respondent's presented row moves when another respondent's order does", {
  # The row-invariance rule, at the one place this layer could break it. It is tempting to
  # notice that every row of a supplied mask agrees and fall through to `raw[, perm]`, which
  # closes any slot no column claims -- and then changing ONE unrelated respondent's order
  # moves everybody else's runs with their own data and their own order unchanged.
  responses <- ord_responses(n = 6L, k = 6L)
  shared <- c(1L, 2L, 3L, 5L, 6L, 7L)              # slot 4 is claimed by nobody
  agreeing <- matrix(shared, 6L, 6L, byrow = TRUE)
  moved <- agreeing
  moved[6L, ] <- c(7L, 6L, 5L, 3L, 2L, 1L)         # one unrelated respondent reorders
  base <- order_presented(responses, cier_prepare(responses, order = agreeing)$order)
  after <- order_presented(responses, cier_prepare(responses, order = moved)$order)
  expect_identical(base[1:5, ], after[1:5, ])
  expect_identical(kernel_longstring(base)[1:5], kernel_longstring(after)[1:5])
  # A shared vector is the same order in a shorter spelling, so it must gather identically
  # -- shape may be a declared compaction and is never recognised from content.
  expect_identical(base,
                   order_presented(responses,
                                   cier_prepare(responses, order = shared)$order))
  # The unclaimed slot stays unclaimed, which is what breaks a run rather than continuing
  # one: an answer nobody exported cannot be asserted to have carried a run on.
  expect_true(all(is.na(base[, 4L])))
})

# ---- the layout statistics ---------------------------------------------------

test_that("the interleaving figure hits its reference points exactly", {
  # The reference points print quotes are computed, not literal, and two of them are exact
  # at every (K, J). A fixed rotation scores ABOVE randomisation, which is why the figure is
  # printed as a number and never as an ordered category name.
  for (dims in list(c(20L, 4L), c(24L, 3L), c(30L, 5L), c(12L, 6L))) {
    k <- dims[[1L]]
    scales <- dims[[2L]]
    responses <- ord_responses(k = k)
    items <- ord_items(k, scales)
    blocked <- cier_prepare(responses, items, order = list(rule = "blocked"))
    rotated <- cier_prepare(responses, items, order = list(rule = "rotate"))
    expect_identical(blocked$design$layout_interleaving, 0, info = k)
    expect_identical(rotated$design$layout_interleaving, 1, info = k)
    expect_identical(blocked$design$layout_scales, scales, info = k)
    # Randomisation lands on 1 - 1/K, which must be computed for THIS design's own K.
    random <- cier_prepare(responses, items,
                           order = list(rule = "permute", per = "respondent",
                                        blocks = rep(1L, k), seed = 4L))
    expect_equal(random$design$layout_interleaving, 1 - 1 / scales, tolerance = 0.08)
    expect_equal(random$design$layout_randomised, 1 - 1 / scales)
  }
})

test_that("the interleaving reference points are computed, never the two literals", {
  # Both literals are wrong in general and each fails in the direction that misreads a
  # design. On unequal scales 1 - 1/K over-states what randomisation gives, so a data set
  # sitting exactly on its own expectation reads as retaining residual blocking; and a fixed
  # rotation cannot reach 1 where one scale holds more than half the items.
  responses <- ord_responses()
  dominant <- data.frame(scale = c(rep("A", 11L), rep(c("B", "C", "D"), each = 3L)),
                         max = 5L, stringsAsFactors = FALSE)
  prepared <- cier_prepare(responses, dominant)
  # S = 11^2 + 3*3^2 = 148, J = 20, K = 4: 1 - (148/20 - 1)/16.
  expect_equal(prepared$design$layout_randomised, 0.6)
  expect_false(isTRUE(all.equal(prepared$design$layout_randomised, 1 - 1 / 4)))
  # (2 * (20 - 11) + 1 - 4) / (20 - 4), since the 11-item scale must run on alone.
  expect_equal(prepared$design$layout_maximum, 0.9375)
  expect_lt(cier_prepare(responses, dominant,
                         order = list(rule = "rotate"))$design$layout_interleaving, 1)
  # Against a simulated expectation rather than a second spelling of the closed form.
  expect_equal(prepared$design$layout_randomised,
               withr::with_seed(4L, ref_randomisation_reference(c(11L, 3L, 3L, 3L))),
               tolerance = 0.02)
  # Equal-length scales are the special case the literal describes, and there it holds.
  equal <- cier_prepare(responses, ord_items())
  expect_equal(equal$design$layout_randomised, 1 - 1 / 4)
  expect_identical(equal$design$layout_maximum, 1)
})

test_that("randomisation within blocks is the reference the recorded order earns", {
  # Where the scales occupy disjoint position spans they can never be adjacent, so the
  # unconstrained expectation is a null the design could not have met. Quoting it would
  # report the only value that design can produce as a failure to randomise.
  responses <- ord_responses()
  items <- ord_items(20L, 2L)
  within <- withr::with_seed(5L, t(vapply(seq_len(40L), function(i) {
    c(sample.int(10L), 10L + sample.int(10L))
  }, integer(20L))))
  prepared <- cier_prepare(responses, items, order = within)
  expect_identical(prepared$design$layout_blocks, 2L)
  expect_equal(prepared$design$layout_randomised, 0)
  expect_equal(prepared$design$layout_interleaving, 0)
  # Randomised across all 20 items instead, the same two scales recover the unconstrained
  # reference -- one block, because every scale's span is then the whole sequence.
  across <- cier_prepare(responses, items,
                         order = list(rule = "permute", per = "respondent", seed = 6L))
  expect_identical(across$design$layout_blocks, 1L)
  expect_equal(across$design$layout_randomised, 1 - 1 / 2)
  # A fixed order records no randomisation to have been constrained, so there are no blocks
  # to recover from it and the reference is the design counterfactual.
  expect_identical(cier_prepare(responses, items)$design$layout_blocks, 1L)
})

test_that("E[e_s] divides by each respondent's last scored position, not by L", {
  # t_max is the respondent's own, so the ratio is taken per respondent and then averaged.
  # Two respondents saw the four items in slots 1..4 and two in slots 3..6, which makes
  # mean-of-ratios, ratio-of-means and the old mean(position)/L three different numbers.
  responses <- ord_responses(n = 4L, k = 4L)
  items <- data.frame(scale = c("A", "A", "B", "B"), max = 5L, stringsAsFactors = FALSE)
  mask <- rbind(c(1L, 2L, 3L, 4L), c(1L, 2L, 3L, 4L),
                c(3L, 4L, 5L, 6L), c(3L, 4L, 5L, 6L))
  prepared <- cier_prepare(responses, items, order = mask)
  expect_identical(prepared$order$length, 6L)
  expect_equal(prepared$design$layout_e_share[["A"]],
               mean(c(1.5 / 4, 1.5 / 4, 3.5 / 6, 3.5 / 6)))
  expect_equal(prepared$design$layout_e_share[["B"]],
               mean(c(3.5 / 4, 3.5 / 4, 5.5 / 6, 5.5 / 6)))
  # Not the ratio of the means, and not the administered length underneath.
  expect_false(isTRUE(all.equal(prepared$design$layout_e_share[["A"]],
                                mean(c(1.5, 1.5, 3.5, 3.5)) / mean(c(4, 4, 6, 6)))))
  expect_false(isTRUE(all.equal(prepared$design$layout_e_share[["A"]],
                                mean(c(1.5, 1.5, 3.5, 3.5)) / 6)))
  expect_identical(prepared$design$layout_onset,
                   "uniform over each respondent's positions up to their own last scored item")
})

test_that("both layout statistics agree with the oracle's second derivation", {
  responses <- ord_responses()
  items <- ord_items()
  scales <- cier_prepare(responses, items)$scales
  labels <- ord_labels(scales, 20L)
  masks <- list(
    columns = seq_len(20L),
    shared = c(seq(1L, 20L, by = 4L), seq(2L, 20L, by = 4L),
               seq(3L, 20L, by = 4L), seq(4L, 20L, by = 4L)),
    per_row = withr::with_seed(3L, t(vapply(seq_len(40L),
                                            function(i) sample.int(20L), integer(20L))))
  )
  for (nm in names(masks)) {
    prepared <- cier_prepare(responses, items, order = masks[[nm]])
    position <- prepared$order$position %||% seq_len(20L)
    len <- prepared$order$length
    expect_equal(prepared$design$layout_interleaving,
                 ref_interleaving(position, labels, len), info = nm)
    # E[e_s] in closed form against the oracle's average over EVERY onset the draw can
    # take. Exact, which is the evidence that the uniform-onset assumption is the one it is
    # exact under.
    for (s in names(scales)) {
      expect_equal(prepared$design$layout_e_share[[s]],
                   ref_e_share(position, scales[[s]]), info = paste(nm, s))
    }
    expect_identical(prepared$design$layout_onset,
                     sprintf("uniform over positions 1..%d, up to the last scored item",
                             len))
  }
})

test_that("the layout abstains with a reason rather than falling back", {
  responses <- ord_responses()
  items <- ord_items()
  # A design declared randomised and never recorded: the column order is the ONE order known
  # to be wrong, so there is no reading to give.
  lost <- cier_prepare(responses, items, order = "lost")
  expect_true(is.na(lost$design$layout_interleaving))
  expect_length(lost$design$layout_e_share, 0L)
  expect_identical(lost$design$layout_reason, order_lost_reason())
  # No scale map: both statistics are about scales, so neither exists.
  bare <- cier_prepare(responses)
  expect_true(is.na(bare$design$layout_interleaving))
  expect_match(bare$design$layout_reason, "scale", fixed = TRUE)
  # One scale: (runs - K) / (J - K) has nothing to be a share of, and NA with a reason is
  # the answer rather than 0, which would read as "perfectly blocked".
  one <- items
  one$scale <- "only"
  single <- cier_prepare(responses, one)
  expect_true(is.na(single$design$layout_interleaving))
  expect_match(single$design$layout_reason, "one item scale")
  # E[e_s] survives it -- it needs no run structure -- so an abstention on one statistic is
  # not an abstention on the other.
  expect_length(single$design$layout_e_share, 1L)
  expect_false(is.na(single$design$layout_e_share[[1L]]))
  # One item per scale: every presented sequence has the same runs, so the figure carries
  # no information about the layout.
  thin <- data.frame(scale = LETTERS[seq_len(20L)], max = 5L, stringsAsFactors = FALSE)
  expect_match(cier_prepare(responses, thin)$design$layout_reason, "one item per scale")
})

test_that("partial coverage is scoped and labelled, never a fall-back", {
  responses <- ord_responses()
  items <- ord_items()
  mask <- matrix(rep(seq_len(20L), each = 40L), 40L, 20L)
  mask[, 5L] <- NA                                  # a column-level gap: everyone's
  mask[1:4, 9L] <- NA                               # a row-level gap: four respondents'
  prepared <- cier_prepare(responses, items, order = mask)
  # The column-level gap leaves everyone one consistent shorter unit, so it is scoped and
  # reported; the row-level gap makes four respondents a different statistic under the same
  # name, so they are dropped from the figure and counted.
  expect_identical(prepared$design$layout_rows, 36L)
  expect_identical(prepared$order$coverage$columns, 19L)
  # Computed on the covered sub-block, which is what the oracle is given.
  labels <- ord_labels(prepared$scales, 20L)
  keep <- prepared$order$position[5:40, , drop = FALSE]
  expect_equal(prepared$design$layout_interleaving,
               ref_interleaving(keep, labels, prepared$order$length))
})

test_that("partial coverage withholds E[e_s] rather than printing a bound as a point", {
  # The two statistics part company here, and the reason is not symmetry: interleaving is a
  # SHAPE statistic of the covered sub-block, so it is legitimately taken on that block and
  # labelled. E[e_s]'s denominator is the LAST SCORED POSITION, which lives outside it -- a
  # column recording no position may have been administered anywhere after the largest one
  # that does, so the quantity is bounded and not identified. A refusal, not an abstention:
  # no number at all, and a reason.
  responses <- ord_responses()
  items <- ord_items()
  mask <- matrix(rep(seq_len(20L), each = 40L), 40L, 20L)
  mask[, c(5L, 6L)] <- NA
  prepared <- cier_prepare(responses, items, order = mask)
  expect_false(is.na(prepared$design$layout_interleaving))
  expect_length(prepared$design$layout_e_share, 0L)
  expect_match(prepared$design$layout_e_share_reason, "bounded rather than identified")
  expect_true(is.na(prepared$design$layout_reason))
  out <- capture.output(print(prepared))
  expect_false(any(grepl("fold spread", out, fixed = TRUE)))
  expect_true(any(grepl("Expected share corrupted by a careless span: not reported", out,
                        fixed = TRUE)))
  # A row-level gap alone is not this case: the respondents short of the rest are dropped
  # from the figure, and for those retained every column carries a position, so t_max is the
  # number rather than a bound.
  holed <- matrix(rep(seq_len(20L), each = 40L), 40L, 20L)
  holed[1:4, 9L] <- NA
  rows_only <- cier_prepare(responses, items, order = holed)
  expect_length(rows_only$design$layout_e_share, 4L)
  expect_true(is.na(rows_only$design$layout_e_share_reason))
})

# ---- the administered length -------------------------------------------------

test_that("every input form can declare the administered length", {
  # L is the support the careless onset is drawn over, and it differs from the largest
  # position observed exactly when the last slots are unrecorded -- which is when it matters
  # most. Inference is the documented fallback and reports a LOWER BOUND, so every form that
  # carries positions has to be able to state the length instead.
  responses <- ord_responses()
  items <- ord_items()
  declared <- structure(seq_len(20L), admin_length = 26L)
  expect_identical(cier_prepare(responses, items, order = declared)$order$length, 26L)
  mask <- matrix(rep(seq_len(20L), each = 40L), 40L, 20L)
  expect_identical(
    cier_prepare(responses, items,
                 order = structure(mask, admin_length = 26L))$order$length, 26L
  )
  carried <- items
  carried$order <- structure(seq_len(20L), admin_length = 26L)
  expect_identical(cier_prepare(responses, carried)$order$length, 26L)
  # Inside a list spec the positions keep the declaration they arrived with, and the spec's
  # own `length` wins where both are given -- so one object cannot mean two lengths.
  expect_identical(cier_prepare(responses, items,
                                order = list(position = declared))$order$length, 26L)
  spec <- list(position = declared, length = 30L)
  expect_identical(cier_prepare(responses, items, order = spec)$order$length, 30L)
  # It is held to the contract the list spec's `length` is held to, and the declaration does
  # not ride along on the positions -- one fact in two places is one the fingerprint could
  # find disagreeing with itself.
  expect_error(cier_prepare(responses, items,
                            order = structure(seq_len(20L), admin_length = 19L)),
               class = "cier_error_input")
  expect_null(attr(cier_prepare(responses, items, order = declared)$order$position,
                   "admin_length"))
  # Absent, the fallback still reports at least k and at least the largest position seen.
  expect_identical(cier_prepare(responses, items,
                                order = replace(seq_len(20L), 3L, 25L))$order$length, 25L)
})

# ---- the generated orders ----------------------------------------------------

test_that("a generated order is validated, seeded locally and reported by per", {
  responses <- ord_responses()
  items <- ord_items()
  # A mistyped rule or per is a typed error -- the one thing an exported constructor's
  # match.arg() would have bought, bought here instead.
  for (spec in list(list(rule = "permuted"), list(rule = "permute", per = "person"),
                    list(rule = "permute", blocks = rep(1L, 19L)),
                    list(rule = "blocked", nope = 1L), list(rule = "rotate"),
                    list(rule = "permute", seed = "nope"),
                    list(rule = "permute", seed = c(1L, 2L)),
                    list(position = seq_len(20L), rule = "permute"), list())) {
    expect_error(cier_prepare(responses, NULL, order = spec),
                 class = "cier_error_input", info = paste(names(spec), collapse = "/"))
  }
  expect_identical(cier_order_rules(), c("columns", "blocked", "rotate", "permute"))
  # `per` is reported separately from `mode`, because one random mix shared by the whole
  # sample is not a randomised design however faithfully it was recorded.
  shared <- cier_prepare(responses, items, order = list(rule = "permute", seed = 1L))
  each <- cier_prepare(responses, items,
                       order = list(rule = "permute", per = "respondent", seed = 1L))
  expect_identical(shared$design$order_mode, each$design$order_mode)
  expect_identical(shared$design$order_per, "sample")
  expect_identical(each$design$order_per, "respondent")
  expect_true(is.matrix(each$order$position))
  expect_false(is.matrix(shared$order$position))
  # `blocks` buys both grains from one argument: a scale grouping and a page one.
  by_scale <- cier_prepare(responses, items,
                           order = list(rule = "permute", per = "respondent",
                                        blocks = items$scale, seed = 1L))
  by_page <- cier_prepare(responses, items,
                          order = list(rule = "permute", per = "respondent",
                                       blocks = rep(1:4, each = 5L), seed = 1L))
  expect_identical(by_scale$design$layout_interleaving, 0)
  expect_identical(by_page$order$position, by_scale$order$position)
  # The draw is seeded locally and on its own substream, so it is reproducible and leaves
  # the caller's stream byte-identical.
  set.seed(99L)
  before <- .Random.seed
  again <- cier_prepare(responses, items,
                        order = list(rule = "permute", per = "respondent", seed = 1L))
  expect_identical(again$order$position, each$order$position)
  expect_identical(.Random.seed, before)
})

test_that("a deterministic rule refuses a per-respondent request", {
  # The expensive silence: a caller who believes each respondent saw their own sequence,
  # and a layout factor whose arms are all one layout. Only "permute" draws, so only
  # "permute" has anything for `per` to decide.
  responses <- ord_responses()
  items <- ord_items()
  for (rule in c("columns", "blocked", "rotate")) {
    err <- tryCatch(cier_prepare(responses, items,
                                 order = list(rule = rule, per = "respondent")),
                    cier_error_input = function(e) e)
    expect_s3_class(err, "cier_error_input")
    expect_identical(cier_condition_data(err)$observed, rule)
  }
  # `per = "sample"` is what those rules do, so it is not refused.
  expect_s3_class(cier_prepare(responses, items,
                               order = list(rule = "blocked", per = "sample")),
                  "cier_data")
})

test_that("a generated identity order is the fixed state, and draws nothing", {
  responses <- ord_responses()
  items <- ord_items()
  expect_identical(cier_prepare(responses, items, order = list(rule = "columns")),
                   cier_prepare(responses, items))
  # And no path that declares no order draws either, which is what keeps this whole layer
  # off every seeded result downstream: a single draw taken here would move every
  # simulation and every battery seeded after it.
  set.seed(20260814L)
  want <- stats::runif(3L)
  set.seed(20260814L)
  invisible(cier_prepare(responses, items))
  invisible(cier_prepare(responses, items, order = "lost"))
  invisible(cier_prepare(responses, items, order = rev(seq_len(20L))))
  expect_identical(stats::runif(3L), want)
})

# ---- the fingerprint ---------------------------------------------------------

test_that("the order is a third hash, never a substitute for either other", {
  # Which hash moved is what names the field that went stale, so a substitution would delete
  # the items guard silently.
  responses <- ord_responses()
  items <- ord_items()
  prepared <- cier_prepare(responses, items, order = rev(seq_len(20L)))
  expect_identical(names(data_fingerprint_fields()), c("raw", "items", "order"))
  edited <- prepared
  edited$order$position <- seq_len(20L)
  err <- tryCatch(check_cier_data(edited), cier_error_stale_data = function(e) e)
  expect_identical(cier_condition_data(err)$field, "order")
  all_three <- edited
  all_three$raw[1L, 1L] <- all_three$raw[1L, 1L] + 1
  all_three$items$reverse_keyed <- !all_three$items$reverse_keyed
  err <- tryCatch(check_cier_data(all_three), cier_error_stale_data = function(e) e)
  expect_identical(cier_condition_data(err)$field, c("raw", "items", "order"))
  # One matrix under two order states is two objects with different fingerprints, so a
  # scoring pass that recovered the order and one that declared it lost cannot be confused.
  expect_false(identical(cier_prepare(responses, items)$fingerprint$order_hash,
                         cier_prepare(responses, items,
                                      order = "lost")$fingerprint$order_hash))
})

# ---- print -------------------------------------------------------------------

test_that("print decodes one respondent's row back into a sequence", {
  # The only defence against the ORIENTATION FLIP. No validator can catch it -- a mask and
  # its inverse are both permutations and are indistinguishable as data -- so the check has
  # to be one a reader can make against their own questionnaire.
  responses <- ord_responses()
  colnames(responses) <- paste0("q", seq_len(20L))
  mask <- matrix(NA_integer_, 40L, 20L)
  mask[] <- rep(seq_len(20L), each = 40L)
  mask[1L, ] <- c(3L, 1L, 2L, 4:20)                # respondent 1 saw q2, q3, q1, q4, ...
  out <- capture.output(print(cier_prepare(responses, ord_items(), order = mask)))
  expect_true(any(grepl("Respondent 1 saw, in order: q2, q3, q1, q4", out, fixed = TRUE)))
  expect_true(any(grepl("transposed", out, fixed = TRUE)))
  # The inverse mask is a valid object that decodes to a DIFFERENT sequence, which is the
  # whole point: the print is what tells the two apart.
  inverse <- mask
  inverse[1L, ] <- order(mask[1L, ])
  flipped <- capture.output(print(cier_prepare(responses, ord_items(), order = inverse)))
  expect_true(any(grepl("Respondent 1 saw, in order: q3, q1, q2, q4", flipped,
                        fixed = TRUE)))
  expect_false(any(grepl("\\", paste(out, collapse = ""), fixed = TRUE)))
})

test_that("print reads all three order branches", {
  skip_on_cran()
  responses <- ord_responses()
  colnames(responses) <- paste0("q", seq_len(20L))
  items <- ord_items()
  # "fixed": the column-order reading with the offer to declare `lost`, never neutral.
  expect_snapshot(print(cier_prepare(responses, items)))
  # "recorded", per respondent, with a joined provenance, an unclaimed slot and a
  # row-level gap -- every clause the recorded branch can carry.
  mask <- matrix(rep(seq_len(15L), each = 40L), 40L, 15L,
                 dimnames = list(NULL, paste0("q", seq_len(15L))))
  mask[, 15L] <- 22L                               # administered past the scored columns
  mask[1:2, 3L] <- NA                              # two respondents short of the rest
  expect_snapshot(print(cier_prepare(responses, items, order = mask)))
  # "lost": the feasibility verdict leads, and the layout abstains with it.
  expect_snapshot(print(cier_prepare(responses, items, order = "lost")))
})
