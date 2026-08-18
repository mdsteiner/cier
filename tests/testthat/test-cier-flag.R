# cier_flag(), the cier_flags record, and the three-valued combination.
#
# ref-vote-combiner.R derives the collapse and the verdict from their truth tables, by
# enumerating the unknowns rather than by the p + z shortcut production uses, so the two
# agree on the specification and not on the implementation.

source(test_path("..", "reference", "ref-vote-combiner.R"))

fl_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = substr(sub("^v_BFI_", "", nm), 1L, 2L),
             reverse_keyed = grepl("_R$", nm), max = 5L, stringsAsFactors = FALSE)
}

# Four columns in two components: three straightlining indices fuse, Mahalanobis stands
# alone. Enough to exercise the collapse, the denominator and the attribution.
fl_scores <- function(n = 394L, methods = c("cier_longstring", "cier_irv",
                                            "cier_lazr", "cier_mahalanobis")) {
  suppressWarnings(cier_score(bfi_careless[seq_len(n), 1:44], fl_items(),
                              methods = methods))
}

fl_cuts <- function(scores, ...) {
  suppressWarnings(cier_find_cutoff(scores, method = "percentile", ...))
}

# ---- the contrast that justifies a two-sided index at all --------------------

test_that("IRV catches alternating ENDPOINTS above and alternating ADJACENT below", {
  # THE WHOLE CASE FOR REGISTERING IRV TWO-SIDED, on constructed rows so it is arithmetic
  # rather than a property of a fixture. Endpoint alternation (1, k, 1, k, ...) has the
  # largest within-person SD a bounded row can have; adjacent alternation (3, 4, 3, 4, ...)
  # has one BELOW a typical respondent's, because a real trait profile varies by more than
  # one category. A one-sided IRV is blind to one of those two by construction, and they are
  # different careless mechanisms.
  k <- 5L
  j <- 20L
  careful <- withr::with_seed(20260817L, {
    t(vapply(seq_len(60L), function(i) {
      pmin(pmax(round(stats::rnorm(j, mean = 3, sd = 1.1)), 1L), k)
    }, numeric(j)))
  })
  endpoints <- matrix(rep(c(1L, k), length.out = j), nrow = 2L, ncol = j, byrow = TRUE)
  adjacent <- matrix(rep(c(3L, 4L), length.out = j), nrow = 2L, ncol = j, byrow = TRUE)
  responses <- rbind(careful, endpoints, adjacent)
  colnames(responses) <- paste0("i", seq_len(j))
  items <- data.frame(scale = rep(c("a", "b"), each = j / 2L),
                      reverse_keyed = FALSE, max = k, stringsAsFactors = FALSE)
  at_endpoints <- nrow(careful) + seq_len(2L)
  at_adjacent <- nrow(careful) + 2L + seq_len(2L)

  scores <- suppressWarnings(cier_score(responses, items, methods = "cier_irv"))
  irv <- scores$value[, "cier_irv"]
  # The two mechanisms sit on OPPOSITE sides of the careful bulk, which is the premise.
  expect_true(all(irv[at_endpoints] > max(irv[seq_len(nrow(careful))])))
  expect_true(all(irv[at_adjacent] < min(irv[seq_len(nrow(careful))])))

  cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile", share = 0.10))
  expect_setequal(cuts$cutoffs$direction, c("upper", "lower"))
  flags <- cier_flag(scores, cuts, kappa = 1L)
  # BOTH mechanisms are flagged, and the record says which end caught each -- which is the
  # part a one-sided rule cannot report even when it happens to catch one of them.
  expect_true(all(flags$flag[at_endpoints, "cier_irv"]))
  expect_true(all(flags$flag[at_adjacent, "cier_irv"]))
  expect_identical(unname(flags$tail[at_endpoints, "cier_irv"]), rep("upper", 2L))
  expect_identical(unname(flags$tail[at_adjacent, "cier_irv"]), rep("lower", 2L))

  # And a one-sided cut on the same scores catches one of them and clears the other, so
  # the two-sided registration is what the second mechanism costs.
  upper_only <- suppressWarnings(
    cier_find_cutoff(irv, method = "percentile", share = 0.10, direction = "upper")
  )
  one_sided <- apply_flag(irv, upper_only$cutoffs$cutoff[[1L]], "upper")
  expect_true(all(one_sided[at_endpoints]))
  expect_false(any(one_sided[at_adjacent]))
})

# ---- the flag table ----------------------------------------------------------

test_that("a flag is three-valued, and neither NA is a FALSE", {
  scores <- fl_scores(120L)
  cuts <- fl_cuts(scores)
  flags <- cier_flag(scores, cuts)
  expect_true(is.logical(flags$flag))
  # One column per SCORE COLUMN, however many tails it was cut at.
  expect_identical(colnames(flags$flag), unique(cuts$cutoffs$column))
  for (j in seq_len(ncol(flags$flag))) {
    column <- colnames(flags$flag)[[j]]
    values <- scores$value[, column]
    resolved <- all(!is.na(cuts$cutoffs$cutoff[cuts$cutoffs$column == column]))
    # A respondent the index abstained on was not evaluated, so the cell is NA. FALSE
    # there would say the rule looked at them and cleared them.
    expect_identical(is.na(flags$flag[, j]) & resolved, unname(is.na(values)),
                     info = column)
  }
})

test_that("an unresolved cutoff leaves its whole column unevaluated", {
  # The order was randomised and never recorded, so the sequence indices score nobody and
  # their percentile cutoff cannot resolve. Every cell of those columns is NA -- not a
  # column of cleared respondents.
  prepared <- cier_prepare(bfi_careless[1:120, 1:44], fl_items(), order = "lost")
  scores <- suppressWarnings(cier_score(prepared, methods = c("cier_longstring",
                                                              "cier_irv")))
  cuts <- fl_cuts(scores)
  flags <- cier_flag(scores, cuts)
  expect_true(all(is.na(flags$flag[, "cier_longstring"])))
  unevaluated <- flags$columns$n_unevaluated[flags$columns$column == "cier_longstring"]
  expect_identical(unevaluated, 120L)
  expect_false(any(is.na(flags$flag[, "cier_irv"])))
})

test_that("a bare score vector flags without naming its tail twice", {
  values <- fl_scores(120L, methods = "cier_longstring")$value[, 1L]
  cuts <- suppressWarnings(cier_find_cutoff(values, direction = "upper",
                                            method = "percentile"))
  flags <- cier_flag(values, cuts, kappa = 1)
  # The tail was named when the cutoff was found; the record carries it from there.
  expect_identical(flags$columns$direction, "upper")
  expect_identical(unname(flags$flag[, 1L]),
                   unname(apply_flag(values, cuts$cutoffs$cutoff[[1L]], "upper",
                                     "inclusive")))
  expect_identical(cier_flagged_cases(flags), which(flags$flag[, 1L] %in% TRUE))
})

test_that("cutoffs from other scores are refused", {
  scores <- fl_scores(120L)
  other <- fl_scores(200L)
  # Cutting one sample and flagging another produces a whole table of plausible flags
  # with nothing to show it went wrong, so the fingerprint is a guard rather than a note.
  expect_error(cier_flag(scores, fl_cuts(other)), class = "cier_error_input")
  expect_error(cier_flag(scores, scores), class = "cier_error_input")
})

test_that("no component to combine is an error, not a sample of cleared respondents", {
  # Every method refused at this resolution, so there is no column, no component and
  # nothing to combine. A verdict here would clear all thirty on no evidence at all.
  items <- data.frame(scale = rep("A", 6L), reverse_keyed = FALSE, max = 5L,
                      stringsAsFactors = FALSE)
  scores <- suppressWarnings(cier_score(bfi_careless[1:30, 1:6], items, by = "scale",
                                        methods = c("cier_longstring", "cier_lazr")))
  cuts <- suppressWarnings(cier_find_cutoff(scores))
  expect_identical(nrow(cuts$cutoffs), 0L)
  flags <- cier_flag(scores, cuts)
  expect_identical(ncol(flags$votes), 0L)
  expect_error(cier_flag(scores, cuts, rule = "joint"), class = "cier_error_input")
  expect_error(cier_flag(scores, cuts, kappa = 1), class = "cier_error_input")
  skip_on_cran()
  expect_false(any(grepl("cut with .", utils::capture.output(print(flags)),
                         fixed = TRUE)))
})

test_that("a record holding several rules per column needs one named", {
  scores <- fl_scores(120L, methods = c("cier_irv", "cier_mahalanobis"))
  many <- suppressWarnings(cier_find_cutoff(scores))
  err <- expect_error(cier_flag(scores, many), class = "cier_error_input")
  expect_identical(cier_condition_data(err)$arg, "selector")
  expect_s3_class(cier_flag(scores, many, selector = "percentile"), "cier_flags")
  # chisq resolves on Mahalanobis alone, and flagging the rest with nothing would shrink
  # the denominator the verdict counts against -- so it is an error, not a dropped column.
  expect_error(cier_flag(scores, many, selector = "chisq"), class = "cier_error_input")
  # A name that is nowhere in the record is a typo, and says so rather than reporting a
  # resolution that failed on every column.
  typo <- expect_error(cier_flag(scores, many, selector = "percentle"),
                       class = "cier_error_input")
  expect_match(conditionMessage(typo), "no rule called")
})

test_that("a rule with no row names the cause, not a resolution that never ran", {
  # Three ways a chosen rule can be missing from a column, and they are different repairs.
  # "It resolved no cutoff" sends the reader to the scores, where nothing is wrong.
  admissibility <- function(scores, selector) {
    cuts <- suppressWarnings(cier_find_cutoff(scores))
    err <- expect_error(cier_flag(scores, cuts, selector = selector),
                        class = "cier_error_input")
    cier_condition_data(err)$reason
  }
  # One upper-tail index to carry the rule, beside a two-sided one and a lower-tail one.
  mixed <- fl_scores(120L, methods = c("cier_longstring", "cier_irv", "cier_ht",
                                       "cier_lazr"))
  curve <- admissibility(mixed, "chord")
  # A two-sided index admits only the rules with a two-sided form, and a one-tailed rule
  # cannot cut the other tail -- Ht flags the lower one.
  expect_match(curve, "both tails", all = FALSE)
  expect_match(curve, "cuts an upper tail", all = FALSE)
  # And a published fraction of the item count is registered by the index that owns it.
  expect_match(admissibility(mixed, "fixed"), "only its own index carries", all = FALSE)
})

# ---- the collapse ------------------------------------------------------------

test_that("correlated indices fuse into one component, per scoring unit", {
  scores <- fl_scores(120L)
  flags <- cier_flag(scores, fl_cuts(scores))
  expect_setequal(colnames(flags$votes), c("straightlining", "cier_mahalanobis"))
  expect_identical(
    flags$components$columns[flags$components$component == "straightlining"],
    commas(c("cier_longstring", "cier_irv", "cier_lazr"))
  )
  # A caller's own map replaces the registered grouping, and must cover every method.
  own <- c(cier_longstring = "runs", cier_irv = "runs", cier_lazr = "runs",
           cier_mahalanobis = "distance")
  expect_setequal(colnames(cier_flag(scores, fl_cuts(scores),
                                     vote_group = own)$votes),
                  c("runs", "distance"))
  expect_error(cier_flag(scores, fl_cuts(scores),
                         vote_group = own[1:2]), class = "cier_error_input")
})

test_that("the collapse is a three-valued OR, matching the oracle", {
  # Every combination of {TRUE, FALSE, NA} over three members of one component, plus a
  # second single-member component, so the group arithmetic is exercised exhaustively.
  cells <- expand.grid(a = c(TRUE, FALSE, NA), b = c(TRUE, FALSE, NA),
                       c = c(TRUE, FALSE, NA))
  flag <- as.matrix(cells)
  colnames(flag) <- c("a", "b", "c")
  component <- c("g", "g", "h")
  got <- collapse_components(flag, component)
  want <- ref_collapse_components(flag, component)
  expect_identical(got, want)
  # Spelled out once, because it is the whole doctrine: a member that abstained might
  # have flagged, so it cannot make the component negative -- but it cannot undo a flag
  # another member already produced either.
  expect_identical(unname(got[cells$a %in% TRUE & is.na(cells$b), "g"]),
                   rep(TRUE, sum(cells$a %in% TRUE & is.na(cells$b))))
  expect_identical(unname(got[cells$a %in% FALSE & is.na(cells$b), "g"]),
                   rep(NA, sum(cells$a %in% FALSE & is.na(cells$b))))
})

# ---- the combination rule ----------------------------------------------------

test_that("the kappa verdict matches the oracle at every threshold", {
  votes <- as.matrix(expand.grid(x = c(TRUE, FALSE, NA), y = c(TRUE, FALSE, NA),
                                 z = c(TRUE, FALSE, NA)))
  evidence <- component_evidence(votes)
  for (kappa in 1:3) {
    expect_identical(verdict_kappa(evidence, kappa), ref_verdict_kappa(votes, kappa),
                     info = paste("kappa", kappa))
  }
})

test_that("the denominator never shrinks", {
  # THE REVERSAL THIS RULE EXISTS FOR. A respondent with one positive and one unresolved
  # component is undetermined at kappa = 2, because the unknown could carry them over.
  # A rule dividing by what was available would call them flagged (1 of 1 resolved) and
  # a rule reading NA as FALSE would call them cleared; both are answers the data does
  # not support.
  votes <- matrix(c(TRUE, NA, FALSE,
                    NA, TRUE, TRUE), nrow = 2L, byrow = TRUE,
                  dimnames = list(NULL, c("a", "b", "c")))
  evidence <- component_evidence(votes)
  expect_identical(evidence$n_components, c(3L, 3L))
  expect_identical(evidence$n_positive, c(1L, 2L))
  expect_identical(verdict_kappa(evidence, 2L), c(NA, TRUE))
  # The second respondent's third component could still take them to three; the first
  # one's cannot, so that is a decided FALSE rather than an undetermined cell.
  expect_identical(verdict_kappa(evidence, 3L), c(FALSE, NA))
  # And the count of components is the same for both respondents, whatever each of them
  # could support.
  expect_identical(evidence$n_resolved, c(2L, 2L))
})

test_that("a component unresolved for the whole sample makes the burden a bound", {
  # Not hypothetical: where presentation order was randomised and never exported, the
  # sequence indices score nobody. At kappa = 1 every respondent no other component
  # flagged is undetermined and NONE is cleared, so the burden is reportable only as a
  # bound -- and print() has to name the component rather than leave it to be inferred.
  prepared <- cier_prepare(bfi_careless[1:120, 1:44], fl_items(), order = "lost")
  scores <- suppressWarnings(cier_score(prepared,
                                        methods = c("cier_longstring",
                                                    "cier_mahalanobis")))
  cuts <- fl_cuts(scores)
  flags <- cier_flag(scores, cuts, kappa = 1)
  dead <- flags$components[flags$components$component == "straightlining", ]
  expect_identical(dead$n_unresolved, 120L)
  expect_identical(dead$n_positive, 0L)
  expect_identical(sum(flags$evidence$status == "cleared"), 0L)
  expect_gt(sum(flags$evidence$status == "undetermined"), 0L)
  skip_on_cran()
  out <- utils::capture.output(print(flags))
  expect_true(any(grepl("Burden is between", out, fixed = TRUE)))
  expect_true(any(grepl("straightlining", out, fixed = TRUE)))
  expect_true(any(grepl("Unresolved for EVERY respondent", out, fixed = TRUE)))
})

test_that("kappa = 1 is the any rule, and kappa above the component count is an error", {
  scores <- fl_scores(120L)
  cuts <- fl_cuts(scores)
  flags <- cier_flag(scores, cuts, kappa = 1)
  any_fired <- rowSums(flags$votes, na.rm = TRUE) > 0L
  expect_identical(flags$evidence$verdict %in% TRUE, any_fired)
  expect_error(cier_flag(scores, cuts, kappa = 5), class = "cier_error_input")
  expect_error(cier_flag(scores, cuts, rule = "kappa"), class = "cier_error_input")
})

test_that("nothing collapses to a verdict until a rule is named", {
  scores <- fl_scores(120L)
  flags <- cier_flag(scores, fl_cuts(scores))
  expect_null(flags$rule)
  expect_true(all(is.na(flags$evidence$verdict)))
  expect_true(all(is.na(flags$evidence$status)))
  # And the extractor says so rather than guessing which rule was meant.
  expect_error(cier_flagged_cases(flags), class = "cier_error_input")
  expect_error(cier_flag(scores, fl_cuts(scores), share = 0.05),
               class = "cier_error_input")
  expect_error(cier_flag(scores, fl_cuts(scores), rule = "joint", kappa = 2),
               class = "cier_error_input")
})

# ---- the review-budget combination -------------------------------------------

test_that("joint takes the top share by component count, over resolved components", {
  scores <- fl_scores()
  cuts <- fl_cuts(scores)
  joint <- cier_flag(scores, cuts, rule = "joint", share = 0.05)
  taken <- which(joint$evidence$verdict %in% TRUE)
  # The workload the budget asked for, give or take the ties it refuses to split.
  expect_gte(length(taken), 1L)
  expect_lte(abs(length(taken) - ceiling(0.05 * 394)), 5L)
  # Ranked by how many components fired: nobody taken has fewer positives than anybody
  # left behind.
  left <- which(joint$evidence$verdict %in% FALSE)
  expect_gte(min(joint$evidence$n_positive[taken]),
             max(joint$evidence$n_positive[left]))
  # And never a respondent no component flagged: the budget is a cap, not a quota.
  expect_true(all(joint$evidence$n_positive[taken] > 0L))
})

test_that("joint clears nobody it could not evaluate, even with nothing to rank", {
  # No component fired anywhere, so there is no line to draw -- and a respondent whose
  # only component went unresolved is undetermined rather than swept into the cleared
  # remainder to make the budget add up.
  prepared <- cier_prepare(bfi_careless[1:60, 1:44], fl_items(), order = "lost")
  scores <- suppressWarnings(cier_score(prepared, methods = "cier_longstring"))
  flags <- cier_flag(scores, fl_cuts(scores), rule = "joint")
  expect_true(all(is.na(flags$evidence$verdict)))
  expect_true(all(flags$evidence$status == "undetermined"))
})

test_that("joint reports the resolved count beside the flag count, and breaks ties", {
  scores <- fl_scores()
  joint <- cier_flag(scores, fl_cuts(scores), rule = "joint")
  expect_true(all(c("n_positive", "n_resolved", "n_unresolved") %in%
                    names(joint$evidence)))
  # The tie-break is the standardised score under each index's registered tail, so two
  # respondents with the same count are separated by how extreme they were -- and never
  # by where they sit in the matrix.
  set.seed(9L)
  perm <- sample(nrow(scores$value))
  shuffled <- scores
  shuffled$value <- scores$value[perm, , drop = FALSE]
  shuffled$reason <- scores$reason[perm, , drop = FALSE]
  shuffled$certified <- scores$certified[perm, , drop = FALSE]
  moved <- cier_flag(shuffled, fl_cuts(shuffled), rule = "joint")
  expect_identical(moved$evidence$verdict, joint$evidence$verdict[perm])
})

# ---- attribution and extraction ----------------------------------------------

test_that("which component supplied each flag is recorded", {
  scores <- fl_scores()
  flags <- cier_flag(scores, fl_cuts(scores), kappa = 1)
  # Whether a combination repairs a panel's blind spot depends on which families are in
  # it, so the per-component contribution is on the record rather than only in a total.
  expect_identical(nrow(flags$components), ncol(flags$votes))
  for (i in seq_len(nrow(flags$components))) {
    g <- flags$components$component[[i]]
    expect_identical(flags$components$n_positive[[i]],
                     sum(flags$votes[, g], na.rm = TRUE))
    # Distinct score columns, not fences: a two-sided index contributes one column to a
    # component whichever of its ends flagged.
    expect_identical(flags$components$n_columns[[i]],
                     length(unique(flags$columns$column[flags$columns$component == g])))
  }
  # The long form is one row per respondent per FENCE, which is one per score column on a
  # one-sided index and two on a two-sided one.
  long <- as.data.frame(flags)
  expect_identical(nrow(long), nrow(flags$flag) * nrow(flags$columns))
  expect_setequal(unique(long$status), c("flagged", "cleared"))
  expect_true(all(long$tail %in% cier_flag_directions()))
  # WHICH TAIL PRODUCED EACH FLAG is on the record, and only where one did.
  expect_identical(dim(flags$tail), dim(flags$flag))
  expect_true(all(is.na(flags$tail) | flags$tail %in% cier_flag_directions()))
  fired <- matrix(flags$flag %in% TRUE, nrow = nrow(flags$flag),
                  dimnames = dimnames(flags$flag))
  expect_identical(!is.na(flags$tail), fired)
})

test_that("cier_flagged_cases returns the respondents the rule flagged, and no others", {
  scores <- fl_scores()
  flags <- cier_flag(scores, fl_cuts(scores), kappa = 1)
  cases <- cier_flagged_cases(flags)
  expect_identical(cases, which(flags$evidence$status == "flagged"))
  # An undetermined respondent is never returned: the rule could not evaluate them, and
  # a short result is absent evidence rather than evidence of attentiveness.
  prepared <- cier_prepare(bfi_careless[1:120, 1:44], fl_items(), order = "lost")
  lost <- suppressWarnings(cier_score(prepared, methods = c("cier_longstring",
                                                            "cier_mahalanobis")))
  undecided <- cier_flag(lost, fl_cuts(lost), kappa = 1)
  expect_false(any(cier_flagged_cases(undecided) %in%
                     which(undecided$evidence$status == "undetermined")))
})

test_that("print renders the locked cli output, with and without a rule", {
  skip_on_cran()
  scores <- fl_scores(60L)
  cuts <- fl_cuts(scores)
  expect_snapshot(print(cier_flag(scores, cuts)))
  expect_snapshot(print(cier_flag(scores, cuts, kappa = 2)))
  expect_snapshot(print(cier_flag(scores, cuts, rule = "joint")))
})

test_that("summary gives the per-fence counts and the vote distribution", {
  skip_on_cran()
  scores <- fl_scores(60L)
  flags <- cier_flag(scores, fl_cuts(scores), kappa = 2)
  expect_snapshot(summary(flags))
  # The two-sided index contributes two fences and one component, and the counts a kappa
  # is chosen from are over components rather than over fences.
  expect_identical(nrow(flags$columns), 5L)
  out <- utils::capture.output(summary(flags))
  expect_true(any(grepl("cier_irv                 lower", out, fixed = TRUE)))
  expect_true(any(grepl("0: ", out, fixed = TRUE)))
})

test_that("flagging is invariant to where a respondent sits", {
  scores <- fl_scores(200L)
  set.seed(6L)
  perm <- sample(nrow(scores$value))
  shuffled <- scores
  shuffled$value <- scores$value[perm, , drop = FALSE]
  shuffled$reason <- scores$reason[perm, , drop = FALSE]
  shuffled$certified <- scores$certified[perm, , drop = FALSE]
  a <- cier_flag(scores, fl_cuts(scores), kappa = 2)
  b <- cier_flag(shuffled, fl_cuts(shuffled), kappa = 2)
  expect_identical(b$flag, a$flag[perm, , drop = FALSE])
  expect_identical(b$votes, a$votes[perm, , drop = FALSE])
  expect_identical(b$evidence$verdict, a$evidence$verdict[perm])
  expect_identical(b$columns, a$columns)
})


# ---- the two combination knobs are exclusive in both directions --------------

test_that("share beside a vote rule aborts instead of being dropped in silence", {
  scores <- fl_scores(200L)
  cuts <- fl_cuts(scores)
  # `share` is `rule = "joint"`'s review budget and belongs to no other rule. All three
  # ways of not naming that rule reach the same typed error: none at all, `kappa` given
  # so the rule is inferred, and `rule = "kappa"` named outright. The middle one used to
  # resolve by votes and record `share = NA` without a word, so a sweep varying one
  # argument list held duplicate vote rows labelled as budget rows.
  expect_error(cier_flag(scores, cuts, share = 0.05), class = "cier_error_input")
  expect_error(cier_flag(scores, cuts, kappa = 2, share = 0.05),
               class = "cier_error_input")
  expect_error(cier_flag(scores, cuts, rule = "kappa", kappa = 2, share = 0.05),
               class = "cier_error_input")
  # The mirror has always aborted, and still does.
  expect_error(cier_flag(scores, cuts, rule = "joint", kappa = 2),
               class = "cier_error_input")
  # Each knob alone is untouched.
  expect_identical(cier_flag(scores, cuts, kappa = 2)$kappa, 2L)
  expect_identical(cier_flag(scores, cuts, rule = "joint", share = 0.05)$share, 0.05)
})
