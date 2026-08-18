# Tests for the psychsyn score -- the psychometric-synonyms C/IER index.
#
# Trust model: the independent oracle (ref_psychsyn) re-derives each respondent's
# correlation across the strongly-positively-correlated item pairs (nested-loop
# pair search + per-row stacked-pair stats::cor()) and never calls the production
# kernel (which discovers pairs from the column-major lower triangle and scores
# every respondent in one vectorised masked-sum pass). The kernel re-sums the same
# Pearson correlation in a different order, so it matches the oracle to ~1e-13,
# held at 1e-12. A separate orthogonal-contrast hand fixture pins the exact pair
# SET and exact +/-1 values with no oracle machinery. The cross-package check pins
# parity with careless::psychsyn(resample_na = FALSE) at 1e-12 (careless's per-row
# cor() over the same stacked pair vectors; no longer bytewise after the kernel was
# vectorised for a 4-6x speedup; the careless default resample_na = TRUE is a
# non-deterministic NA fallback deliberately not reproduced). The property /
# regression block targets each documented mutant (antonym threshold instead of
# synonym, upper-triangle pair duplication, resample_na fallback instead of NA,
# reverse-keying before pairing).

source(test_path("..", "reference", "ref-psychsyn-meade-craig-2012.R"))

# A reproducible matrix with genuine synonym pairs: three latent factors each
# driving a cluster of `per` items with small noise, so within-cluster items
# correlate well above 0.60 (about 0.9) and cross-cluster items near 0. Within-pair
# agreement varies with the noise, so the scored values span a range (not a
# constant +1) -- needed for the direction test.
syn_matrix <- function(n = 60L, per = 3L, seed = 42L, noise = 0.35) {
  withr::with_seed(seed, {
    mk <- function() {
      f <- stats::rnorm(n)
      vapply(seq_len(per), function(j) f + stats::rnorm(n, 0, noise),
             numeric(n))
    }
    x <- cbind(mk(), mk(), mk())
  })
  storage.mode(x) <- "double"
  x
}

# Orthogonal-contrast hand fixture (n = 4 respondents, 6 items in 3 synonym
# pairs). Items {1,2}, {3,4}, {5,6} are equal columns (within-pair r = 1); the
# three base columns are the mutually orthogonal Hadamard contrasts of order 4
# (every cross-pair correlation exactly 0). The qualifying pair set is therefore
# EXACTLY {(2,1), (4,3), (6,5)} -- worked by hand, no oracle. Each pair's columns
# are identical, so every respondent's stacked pair vectors are equal: synonym
# correlation +1 for a varying row, NA for the all-constant straightliner (row 1).
hand_fixture <- function() {
  a <- c(4, 4, 2, 2)   # contrast (1, 1, -1, -1)
  b <- c(4, 2, 4, 2)   # contrast (1, -1, 1, -1)
  c3 <- c(4, 2, 2, 4)  # contrast (1, -1, -1, 1)
  m <- cbind(a, a, b, b, c3, c3)
  dimnames(m) <- NULL
  storage.mode(m) <- "double"
  m
}

# ---- Independent oracle parity (1e-12) --------------------------------------

test_that("cier_psychsyn$value equals the oracle on a complete matrix", {
  x <- syn_matrix(n = 50L, seed = 2026L)
  expect_equal(score_of("cier_psychsyn", x)$value, ref_psychsyn(x, 0.60),
               tolerance = 1e-12)
})

test_that("cier_psychsyn$value equals the oracle when rows carry NAs", {
  x <- syn_matrix(n = 50L, seed = 99L)
  x[3L, c(1L, 4L)] <- NA           # a few cells dropped, still scored
  x[10L, 1L:8L] <- NA              # most pairs gone -> too few -> abstains
  x[20L, ] <- NA                   # all-NA respondent -> abstains
  ours <- score_of("cier_psychsyn", x)$value
  expect_equal(ours, ref_psychsyn(x, 0.60), tolerance = 1e-12)
  expect_true(is.na(ours[[20L]]))
})

test_that("cier_psychsyn$value equals the hand-computed fixture exactly", {
  # Pair set is the three orthogonally-separated synonym pairs; every non-constant
  # respondent scores exactly +1, the all-constant row abstains (NA).
  expect_equal(suppressWarnings(score_of("cier_psychsyn", hand_fixture()))$value,
               c(NA, 1, 1, 1), tolerance = 1e-12)
})

# ---- Cross-package parity: careless::psychsyn (bytewise) --------------------

test_that("cier_psychsyn matches careless::psychsyn on careless_dataset (1e-12)", {
  # GENUINE cross-package parity: careless::syn_for_one scores each row as
  # cor(cbind(a, b), use = "pairwise.complete.obs")[1, 2] over the FULL (not
  # complete-filtered) pair vectors. The vectorised masked-sum kernel (one rowSums
  # pass, not a per-row cor()) agrees to ~1e-13, held at 1e-12 -- summation order
  # only, not bytewise after the 4-6x-speedup vectorisation. Holds for
  # resample_na = FALSE (careless's default resample_na = TRUE is a
  # non-deterministic NA fallback cier does not reproduce). The dataset (careless
  # 1.2.2) carries 53 synonym pairs at r > 0.60 and two natural NA respondents, so
  # this also pins NA agreement.
  skip_if_not_installed("careless")
  raw <- careless::careless_dataset
  responses <- unname(as.matrix(raw))
  storage.mode(responses) <- "double"
  ours <- score_of("cier_psychsyn", responses)$value
  theirs <- careless::psychsyn(raw, critval = 0.60, resample_na = FALSE)
  expect_equal(ours, as.numeric(theirs), tolerance = 1e-12)
})

# ---- Pair discovery / regression --------------------------------------------

test_that("find_item_pairs selects exactly the synonym pairs (no cross, no dupes)", {
  # The orthogonal hand fixture has EXACTLY three qualifying synonym pairs. A
  # mutant that scans the upper triangle too would return six (each pair twice)
  # and break the oracle / bytewise parity; the count + set pin it here directly.
  pairs <- find_item_pairs(hand_fixture(), 0.60, "syn")
  expect_identical(nrow(pairs), 3L)
  expect_true(all(pairs[, 1L] > pairs[, 2L]))    # larger item index first
  got <- apply(pairs, 1L, function(r) paste(sort(r), collapse = "-"))
  expect_setequal(got, c("1-2", "3-4", "5-6"))
  # The same orthogonal data has no antonym pairs (all cross-correlations are 0).
  expect_identical(nrow(find_item_pairs(hand_fixture(), 0.60, "ant")), 0L)
})

test_that("an injected cor_mat reproduces the default path byte-identically", {
  # cor_mat lets a multi-threshold caller (the critical_r sweep, the scorers'
  # shared discovery + scoring) build the p x p pairing correlation once; injecting
  # pairing_cor(x) must change nothing.
  x <- syn_matrix(n = 30L, seed = 4L)
  cm <- pairing_cor(x)
  expect_identical(find_item_pairs(x, 0.60, "syn", cor_mat = cm),
                   find_item_pairs(x, 0.60, "syn"))
  expect_identical(kernel_psychsyn(x, 0.60, "syn", cor_mat = cm),
                   kernel_psychsyn(x, 0.60, "syn"))
})

test_that("chunked synonym scoring matches the default kernel", {
  x <- syn_matrix(n = 30L, seed = 4L)
  expect_equal(kernel_psychsyn(x, 0.60, "syn", chunk_cells = 60L),
               kernel_psychsyn(x, 0.60, "syn"),
               tolerance = 1e-12)
})

test_that("the synonym / antonym branch selects on the correct sign of r", {
  # Items 1 and 2 are perfectly NEGATIVELY correlated (r = -1); the rest are
  # orthogonal. The antonym branch must select (2, 1); the synonym branch must
  # select nothing. A wrong-sign mutant (< -r vs > r swapped) inverts both. This
  # also exercises the shared kernel's "ant" path that psychant wires.
  a <- c(4, 4, 2, 2)
  neg <- c(2, 2, 4, 4)             # = -a (shifted): r(a, neg) = -1
  b <- c(4, 2, 4, 2)
  c3 <- c(4, 2, 2, 4)
  m <- cbind(a, neg, b, c3)
  dimnames(m) <- NULL
  storage.mode(m) <- "double"
  ant <- find_item_pairs(m, 0.60, "ant")
  expect_identical(nrow(ant), 1L)
  expect_identical(as.integer(ant[1L, ]), c(2L, 1L))   # larger item index first
  expect_identical(nrow(find_item_pairs(m, 0.60, "syn")), 0L)
})


test_that("scored synonym values are finite, within [-1, 1], and vary per respondent", {
  v <- score_of("cier_psychsyn", syn_matrix(n = 60L, seed = 7L))$value
  scored <- v[!is.na(v)]
  expect_gt(length(scored), 0L)
  expect_true(all(is.finite(scored)))
  expect_true(all(scored >= -1 & scored <= 1))
  # The score is ONE stacked correlation per respondent, so it varies row to row.
  # A mutant that returns the (constant) whole-sample inter-item r averaged over
  # the qualifying pairs would make every scored value identical.
  expect_gt(length(unique(round(scored, 8L))), 1L)
})

test_that("a straightliner (zero-variance pair side) abstains, not a resampled value", {
  # A constant row has zero variance on each pair side, so the synonym
  # correlation is NA. A resample_na-fallback mutant would impute a non-NA
  # permutation value instead; we require NA.
  x <- syn_matrix(n = 20L, seed = 5L)
  x[2L, ] <- 3                      # constant straightliner
  out <- suppressWarnings(score_of("cier_psychsyn", x))
  expect_true(is.na(out$value[[2L]]))
  expect_false(is.na(out$value[[1L]]))
})


# ---- The two diagnostics ----------------------------------------------------

test_that("the pair count and the strongest in-tail r travel with EVERY result", {
  # The point of the pair: an all-NA psychsyn column is otherwise indistinguishable from
  # a scoring failure. So both numbers must be there on a column that scored everyone, on
  # one that scored nobody because a single pair qualified, and on one that scored nobody
  # because none did -- the middle case being the one a threshold-specific warning payload
  # never reaches.
  x <- syn_matrix(n = 40L, seed = 11L)
  strongest <- max(pairing_cor(x)[lower.tri(diag(ncol(x)))], na.rm = TRUE)
  for (cr in c(0.60, 0.99)) {
    dg <- suppressWarnings(score_of("cier_psychsyn", x,
                                    control = list(critical_r = cr)))$diagnostics
    expect_equal(dg$strongest_r, strongest, tolerance = 1e-12)
    expect_identical(dg$n_pairs, nrow(find_item_pairs(x, cr, "syn")))
    expect_identical(dg$pair_rule, "absolute")
    expect_identical(dg$n_candidate_pairs, as.integer(choose(ncol(x), 2L)))
  }
  # The one- and two-pair branch: exactly one pair clears, nobody is scored, and the
  # diagnostic is still reported. A threshold just under the strongest correlation
  # isolates it.
  one <- suppressWarnings(score_of("cier_psychsyn", x,
                                   control = list(critical_r = strongest - 1e-6)))
  expect_identical(one$diagnostics$n_pairs, 1L)
  expect_equal(one$diagnostics$strongest_r, strongest, tolerance = 1e-12)
  expect_true(all(is.na(one$value)))
  expect_match(one$reason[[1L]], "only 1 pair clears critical_r")
})

test_that("strongest_r reports the reference's tail, and the antonym tail is signed", {
  # Discovery decides the diagnostic: with a `reference` the number must describe where
  # the pairs were looked for, not where the scores were taken.
  x <- syn_matrix(n = 40L, seed = 12L)
  ref <- withr::with_seed(3L, matrix(stats::runif(30L * ncol(x)), 30L, ncol(x)))
  dg <- suppressWarnings(score_of("cier_psychsyn", x,
                                  control = list(reference = ref))$diagnostics)
  expect_equal(dg$strongest_r, max(pairing_cor(ref)[lower.tri(diag(ncol(x)))], na.rm = TRUE),
               tolerance = 1e-12)
  # The antonym index reports the most NEGATIVE correlation, so the sign says which tail
  # was searched rather than needing a second field to say it.
  ant <- suppressWarnings(score_of("cier_psychant", x))$diagnostics
  expect_equal(ant$strongest_r, min(pairing_cor(x)[lower.tri(diag(ncol(x)))], na.rm = TRUE),
               tolerance = 1e-12)
  expect_lt(ant$strongest_r, 0)
})

# ---- The relative pair rule (top_pairs), off by default ---------------------

test_that("top_pairs takes the m strongest pairs and records that it did", {
  x <- syn_matrix(n = 40L, seed = 13L)
  out <- score_of("cier_psychsyn", x, control = list(top_pairs = 4L))
  expect_identical(out$diagnostics$n_pairs, 4L)
  expect_identical(out$diagnostics$pair_rule, "relative")
  # The selected set is exactly the four strongest pairs of the candidate pool.
  tbl <- cier_synonym_pairs(x, critical_r = NULL)
  got <- top_item_pairs(4L, "syn", pairing_cor(x))
  expect_setequal(paste(got[, 1L], got[, 2L]),
                  paste(tbl$item_i[1:4], tbl$item_j[1:4]))
})

test_that("the relative rule cannot decline where the absolute rule does", {
  # The property it is carried to expose, and the reason it is never the default: at a
  # threshold no pair clears, the absolute rule refuses and this one still returns pairs.
  x <- syn_matrix(n = 30L, seed = 14L)
  absolute <- suppressWarnings(score_of("cier_psychsyn", x,
                                        control = list(critical_r = 0.99)))
  expect_true(all(is.na(absolute$value)))
  relative <- score_of("cier_psychsyn", x,
                       control = list(critical_r = 0.99, top_pairs = "matched"))
  expect_gt(sum(!is.na(relative$value)), 0L)
  expect_identical(relative$diagnostics$pair_rule, "relative")
})

test_that("the matched count's floor of 5 binds where 5% of the candidates would not", {
  # THE ARITHMETIC TRAP. The floor binds on SELECTED pairs while the abstention rule
  # counts them too -- so without it a 10-item scale would score everyone on 3 pairs and
  # an 8-item scale on 2, where a within-person correlation over two points is +/-1 with
  # probability 1, and neither would abstain.
  expect_identical(matched_pair_count(45L), 5L)     # 10 items: 5% of 45 is 3
  expect_identical(matched_pair_count(28L), 5L)     # 8 items:  5% of 28 is 2
  expect_identical(matched_pair_count(1770L), 30L)  # 60 items: 5% is 89, capped
  expect_identical(matched_pair_count(2L), 2L)      # never more than the pool holds
  for (p in c(8L, 10L)) {
    x <- syn_matrix(n = 30L, per = p / 2L, seed = 15L)[, seq_len(p), drop = FALSE]
    out <- score_of("cier_psychsyn", x, control = list(top_pairs = "matched"))
    expect_identical(out$diagnostics$n_pairs, 5L)
  }
})

test_that("the minimum-pairs floor counts SELECTED pairs under the relative rule too", {
  # Asking for two pairs is asking for a correlation over two points: the index must
  # abstain and say which count decided it, not score everyone at +/-1.
  x <- syn_matrix(n = 30L, seed = 16L)
  out <- suppressWarnings(score_of("cier_psychsyn", x, control = list(top_pairs = 2L)))
  expect_true(all(is.na(out$value)))
  expect_identical(out$diagnostics$n_pairs, 2L)
  expect_match(out$reason[[1L]], "only 2 candidate pairs to select from")
  # Three is the accept side, from the same fixture.
  expect_gt(sum(!is.na(score_of("cier_psychsyn", x,
                                control = list(top_pairs = 3L))$value)), 0L)
})

test_that("the print block reports pair evidence per scale, and survives an all-NA tail", {
  # The scale-resolution branch: one line per method with the pair range, the count of
  # scales that found none, and the strongest-r span. A scale whose items are all constant
  # has no defined correlation, so the span must degrade to NA rather than to min()'s
  # empty-vector Inf.
  x <- cbind(syn_matrix(n = 30L, per = 3L, seed = 18L)[, 1:6], matrix(3, 30L, 3L))
  items <- data.frame(scale = rep(c("a", "b", "c"), each = 3L),
                      reverse_keyed = FALSE, max = 5L)
  out <- suppressWarnings(cier_score(x, items, methods = "cier_psychsyn", by = "scale",
                                     control = list(cier_psychsyn =
                                                      list(critical_r = 0.5))))
  line <- grep("^\\s+cier_psychsyn:", utils::capture.output(print(out)), value = TRUE)
  expect_match(paste(line, collapse = " "), "pairs over 3 scales")
  expect_match(paste(line, collapse = " "), "with none")
  # Scale "c" is constant throughout, so its strongest_r is NA and it is excluded from the
  # span rather than poisoning it.
  expect_true(is.na(out$diagnostics[["cier_psychsyn@c"]]$strongest_r))
  expect_false(any(grepl("Inf", line, fixed = TRUE)))
  # summary() takes the per-column form, which keys on the column and not the method id.
  expect_true(any(grepl("cier_psychsyn@a:", utils::capture.output(summary(out)))))
})

test_that("top_pairs is NULL by default and a mistyped one is a typed error", {
  x <- syn_matrix(n = 20L, seed = 17L)
  expect_identical(score_of("cier_psychsyn", x)$diagnostics$pair_rule, "absolute")
  expect_identical(score_of("cier_psychsyn", x,
                            control = list(top_pairs = NULL))$diagnostics$pair_rule,
                   "absolute")
  # A mistyped string must not fall back on the default: the two rules answer different
  # questions and only one of them can decline.
  for (bad in list("Matched", "auto", 0L, -1L, 2.5, c(3L, 4L), NA_integer_, TRUE)) {
    expect_error(score_of("cier_psychsyn", x, control = list(top_pairs = bad)),
                 class = "cier_error_input")
  }
})

# ---- Edge cases -------------------------------------------------------------

test_that("critical_r too high finds no pairs: every row abstains and flags nobody", {
  # No inter-item correlation clears 0.99: no synonym pairs, every value NA, and the
  # percentile cutoff has no finite values to rank -- it warns and returns NA, and
  # an NA cutoff flags no one (the documented 100%-NA-at-high-r path).
  suppressWarnings(expect_warning(out <- score_of("cier_psychsyn", syn_matrix(n = 30L),
                                                  control = list(critical_r = 0.99)),
                                  class = "cier_warning_insufficient_items"))
  expect_true(all(is.na(out$value)))
})

test_that("the no-pairs warning is the tailored one: cause, remedy, and ONE warning only", {
  # The generic percentile abstention names neither cause nor fix. The no-pairs
  # path replaces it with a cier_warning_no_pairs naming critical_r, the strongest
  # in-tail r, and the cier_psychsyn_critval() sweep, muffling the redundant generic
  # warning; the record's own wholesale-abstention warning travels beside it and says
  # something different, so the cause-specific one is picked out here.
  w <- testthat::capture_warnings(out <- score_of("cier_psychsyn", syn_matrix(n = 30L),
                                                  control = list(critical_r = 0.99)))
  w <- w[grepl("^No (synonym|antonym) pairs clear", w)]
  expect_length(w, 1L)
  expect_match(w, "No synonym pairs clear")
  expect_match(w, "cier_psychsyn_critval")
  # The synonym sweep hint stays bare -- only the antonym path adds
  # `antonym = TRUE` (asserted in test-cier-psychant.R).
  expect_false(any(grepl("antonym", w, fixed = TRUE)))
  cond <- tryCatch(score_of("cier_psychsyn", syn_matrix(n = 30L),
                            control = list(critical_r = 0.99)),
                   warning = function(w) w)
  expect_s3_class(cond, "cier_warning_no_pairs")
  expect_identical(cier_condition_data(cond)$critical_r, 0.99)
  # A respondent-level abstention with pairs PRESENT keeps the generic warning (the
  # tailored message would mis-state the cause): only cluster 1's first two items
  # survive, so ONE pair qualifies but every respondent has a single complete pair
  # (k = 1 <= 2) and abstains.
  x <- syn_matrix(n = 30L, seed = 3L)
  x[, 3L:9L] <- NA_real_
  cond_na <- tryCatch(score_of("cier_psychsyn", x), warning = function(w) w)
  expect_false(inherits(cond_na, "cier_warning_no_pairs"))
  expect_s3_class(cond_na, "cier_warning_insufficient_items")
})

test_that("a respondent with fewer than three complete pairs abstains; rows stay aligned", {
  x <- syn_matrix(n = 12L, seed = 3L)
  x[5L, 1L:8L] <- NA                # leaves too few complete pairs -> abstains
  out <- suppressWarnings(score_of("cier_psychsyn", x))
  expect_true(is.na(out$value[[5L]]))
  expect_false(is.na(out$value[[1L]]))
  expect_false(is.na(out$value[[12L]]))
})

test_that("the complete-pair boundary is exactly three: three scores, two abstains", {
  # syn_matrix has three clusters of three items (cols 1-3, 4-6, 7-9); all three
  # within-cluster pairs qualify (r ~ 0.89). Leaving only cluster 1 gives EXACTLY
  # three complete pairs -> scored (n_complete = 3); leaving only its first two
  # items gives one complete pair -> abstains. Pins the n_complete <= 2 -> NA /
  # >= 3 -> scored knife-edge from both sides; an off-by-one flips one assertion.
  x <- syn_matrix(n = 30L, seed = 8L)
  x[3L, 4L:9L] <- NA               # cluster 1 intact -> exactly 3 complete pairs
  x[7L, 3L:9L] <- NA               # only items 1-2 left -> 1 complete pair
  out <- score_of("cier_psychsyn", x)
  expect_false(is.na(out$value[[3L]]))
  expect_true(is.na(out$value[[7L]]))
})

test_that("a constant item column drops out of pairing without leaking a warning", {
  # A zero-variance item makes stats::cor() emit a base-R, locale-dependent
  # "standard deviation is zero" warning; pairing_cor() must suppress it (the
  # package signals only typed cli conditions) and just not pair the constant item.
  # The remaining synonym pairs still score, so no abstention warning fires either
  # -- the call is warning-free.
  x <- syn_matrix(n = 40L, seed = 6L)
  x[, 5L] <- 3                       # a constant (straightlined) item column
  expect_no_warning(out <- score_of("cier_psychsyn", x, control = list(critical_r = 0.5)))
  expect_gt(sum(!is.na(out$value)), 0L)
})

# ---- Cutoff: default, share override, NO-FLIP direction ---------------------


test_that("invalid critical_r values are typed input errors", {
  x <- syn_matrix(n = 10L)
  expect_error(score_of("cier_psychsyn", x, control = list(critical_r = 0)),
               class = "cier_error_input")
  expect_error(score_of("cier_psychsyn", x, control = list(critical_r = 1)),
               class = "cier_error_input")
  expect_error(score_of("cier_psychsyn", x, control = list(critical_r = -0.5)),
               class = "cier_error_input")
  expect_error(score_of("cier_psychsyn", x, control = list(critical_r = c(0.3, 0.4))),
               class = "cier_error_input")
  expect_error(score_of("cier_psychsyn", x, control = list(critical_r = NA_real_)),
               class = "cier_error_input")
})


# ---- Clean-reference pairing ------------------------------------------------

# A contaminated battery: a careful arm (30 rows) carrying syn_matrix's three
# strong synonym clusters (strongest inter-item r ~ 0.94) plus a careless arm
# (90 rows) of uniform noise over the same value range. The careless majority
# dilutes the WHOLE-sample inter-item correlations to ~0.21 (below any sane
# critical_r), so whole-sample self-pairing finds ZERO pairs and the index abstains
# for everyone -- the documented contamination failure. Discovering pairs on the
# careful arm (reference) restores them; `careful` is the study's leakage-protocol
# mask.
contaminated_syn <- function(n_careful = 30L, n_careless = 90L, seed = 13L) {
  careful_mat <- syn_matrix(n = n_careful, per = 3L, seed = 101L, noise = 0.35)
  careless <- withr::with_seed(seed, {
    matrix(stats::runif(n_careless * ncol(careful_mat),
                        min = min(careful_mat), max = max(careful_mat)),
           nrow = n_careless, ncol = ncol(careful_mat))
  })
  x <- rbind(careful_mat, careless)
  storage.mode(x) <- "double"
  list(x = x, careful = c(rep(TRUE, n_careful), rep(FALSE, n_careless)))
}

test_that("reference == the analysis sample reproduces the default path byte-for-byte", {
  # Self-reference must change NOTHING: NULL, a full TRUE mask, all row indices, and
  # the analysis matrix itself all discover pairs on the same data, so values are
  # byte-identical to the no-reference call. Pins that `reference` only moves pair
  # DISCOVERY, never scoring (always the full sample) -- default path unchanged.
  x <- syn_matrix(n = 50L, seed = 2026L)
  base <- score_of("cier_psychsyn", x)$value
  expect_identical(score_of("cier_psychsyn", x, control = list(reference = NULL))$value, base)
  expect_identical(
    score_of("cier_psychsyn", x, control = list(reference = rep(TRUE, nrow(x))))$value,
    base
  )
  expect_identical(score_of("cier_psychsyn", x, control = list(reference = seq_len(nrow(x))))$value,
                   base)
  expect_identical(score_of("cier_psychsyn", x, control = list(reference = x))$value, base)
})

test_that("reference discovers pairs on the subset but scores the full sample (oracle, 1e-12)", {
  # Pairs come from the careful arm; all 120 respondents are scored on those pairs.
  # The independent oracle re-derives the construction (pairs from cor(reference),
  # per-row stacked-pair correlation over the full sample) and NEVER calls the
  # production resolver. A mutant scoring on the reference subset would return 30
  # values, not 120, and miss the oracle.
  fx <- contaminated_syn()
  out <- score_of("cier_psychsyn", fx$x, control = list(critical_r = 0.50, reference = fx$careful))
  expect_identical(length(out$value), nrow(fx$x))
  expect_equal(out$value,
               ref_psychsyn_ref(fx$x, fx$x[fx$careful, ], 0.50),
               tolerance = 1e-12)
  # An external clean SAMPLE (a separate matrix, not a subset) is the same contract.
  ext <- syn_matrix(n = 40L, seed = 77L)               # clean reference sample
  y <- syn_matrix(n = 25L, seed = 5L)
  expect_equal(score_of("cier_psychsyn", y, control = list(reference = ext))$value,
               ref_psychsyn_ref(y, ext, 0.60), tolerance = 1e-12)
})

test_that("a clean reference recovers pairs that whole-sample pairing loses to contamination", {
  # The documented contamination finding: at the relaxed critical_r = 0.50 the
  # whole-sample inter-item correlations (~0.21) clear no pair, so the default call
  # abstains for EVERYONE and warns; the careful-arm reference surfaces the pairs,
  # scores all 120, and the careless rows -- whose synonym answers decouple -- fall
  # on the flagged lower tail.
  fx <- contaminated_syn()
  cond <- tryCatch(score_of("cier_psychsyn", fx$x, control = list(critical_r = 0.50)),
                   warning = function(w) w)
  expect_s3_class(cond, "cier_warning_no_pairs")
  default <- suppressWarnings(score_of("cier_psychsyn", fx$x, control = list(critical_r = 0.50)))
  expect_true(all(is.na(default$value)))                # whole-sample: nobody scored
  out <- score_of("cier_psychsyn", fx$x, control = list(critical_r = 0.50, reference = fx$careful))
  expect_identical(sum(!is.na(out$value)), nrow(fx$x))  # reference: everyone scored
  expect_lt(mean(out$value[!fx$careful]), mean(out$value[fx$careful]))  # direction
})

test_that("the no-pairs warning's strongest_r comes from the reference, not the analysis data", {
  # When the reference clears no pair, the warning must name the reference's
  # strongest in-tail correlation (where discovery happened), not the analysis
  # sample's. Here the analysis data carries strong synonym structure but the
  # reference (noise) does not, so the fired warning's strongest_r reflects the
  # weak reference.
  x <- syn_matrix(n = 40L, seed = 7L)                  # strong structure
  ref <- withr::with_seed(3L, matrix(stats::runif(30L * ncol(x), 0, 1),
                                     nrow = 30L, ncol = ncol(x)))  # weak noise ref
  cond <- tryCatch(score_of("cier_psychsyn", x, control = list(critical_r = 0.60, reference = ref)),
                   warning = function(w) w)
  expect_s3_class(cond, "cier_warning_no_pairs")
  strongest_ref <- max(pairing_cor(ref)[lower.tri(diag(ncol(x)))], na.rm = TRUE)
  expect_equal(cier_condition_data(cond)$strongest_r, strongest_ref,
               tolerance = 1e-12)
  expect_lt(cier_condition_data(cond)$strongest_r, 0.60)  # not the strong analysis r
})

test_that("invalid reference selectors are typed input errors", {
  x <- syn_matrix(n = 20L, seed = 4L)
  expect_pairing_reference_rejected("cier_psychsyn", x)   # shared selector validation
  # A malformed external sample must blame `reference`, not the valid `responses`:
  # the typed condition's $arg names the offending argument.
  cond <- tryCatch(score_of("cier_psychsyn", x, control = list(reference = matrix("a", 5L,
                                                                                  ncol(x)))),
                   error = function(e) e)
  expect_identical(cier_condition_data(cond)$arg, "reference")
})

test_that("a reference of exactly three rows is accepted (the >= 3 boundary, accept side)", {
  # The rejected side is pinned above (2 rows -> error); this pins the ACCEPT side so
  # a mutant demanding >= 4 rows cannot hide. Both the subset-index and
  # external-matrix forms select exactly three reference rows and must score (or
  # abstain) WITHOUT a too-few-rows abort -- under a >= 4 mutant the scorer would
  # raise cier_error_input here and the value comparison would error.
  x <- syn_matrix(n = 25L, seed = 4L)
  expect_equal(suppressWarnings(score_of("cier_psychsyn", x,
                                         control = list(reference = 1:3L))$value),
               ref_psychsyn_ref(x, x[1:3, ], 0.60), tolerance = 1e-12)
  expect_equal(suppressWarnings(score_of("cier_psychsyn", x,
                                         control = list(reference = x[1:3, ]))$value),
               ref_psychsyn_ref(x, x[1:3, ], 0.60), tolerance = 1e-12)
})

test_that("a double (non-integer-typed) index vector is a subset selector, not a sample", {
  # Real callers pass c(1, 2, 3) (double), not seq_len()'s integer. A double vector
  # has no dim, so it is a SUBSET selector (row indices), never an external sample.
  # A mutant accepting only integer-typed indices would route the double to the
  # external-sample branch -> check_responses on a bare vector -> error.
  fx <- contaminated_syn()
  idx <- as.double(which(fx$careful))
  expect_equal(score_of("cier_psychsyn", fx$x, control = list(critical_r = 0.50,
                                                              reference = idx))$value,
               ref_psychsyn_ref(fx$x, fx$x[fx$careful, ], 0.50), tolerance = 1e-12)
  expect_error(score_of("cier_psychsyn", fx$x, control = list(reference = c(1, 2, 999))),
               # double out-of-range
               class = "cier_error_input")
})

test_that("a column-reordered external reference is aligned by name, not silently mispaired", {
  # Pairing is positional, so a same-items sample in a different column order would
  # discover the WRONG pairs. When both carry names, the sample is reordered to the
  # analysis column order: a reshuffled sample must give the SAME result as the
  # in-order one (and match the oracle on the in-order sample).
  x <- syn_matrix(n = 30L, seed = 4L)
  colnames(x) <- paste0("i", seq_len(ncol(x)))
  ext <- syn_matrix(n = 40L, seed = 8L)
  colnames(ext) <- colnames(x)
  perm <- c(3L, 1L, 2L, 6L, 4L, 5L, 9L, 7L, 8L)     # a within/cross-cluster shuffle
  ext_shuffled <- ext[, perm]
  expect_equal(score_of("cier_psychsyn", x, control = list(reference = ext_shuffled))$value,
               score_of("cier_psychsyn", x,
                        control = list(reference = ext))$value, tolerance = 1e-12)
  expect_equal(score_of("cier_psychsyn", x, control = list(reference = ext_shuffled))$value,
               ref_psychsyn_ref(x, ext, 0.60), tolerance = 1e-12)
})

test_that("a named external reference measuring different items is a typed error (same ncol)", {
  # An ncol-only check would pass this (same item COUNT); name alignment catches the
  # differing item SETS that positional pairing would silently mispair.
  x <- syn_matrix(n = 30L, seed = 4L)
  colnames(x) <- paste0("i", seq_len(ncol(x)))
  ext <- syn_matrix(n = 40L, seed = 8L)
  colnames(ext) <- paste0("j", seq_len(ncol(ext)))
  expect_error(score_of("cier_psychsyn", x, control = list(reference = ext)),
               class = "cier_error_input")
})

# ---- print snapshot (locked; direction = lower) -----------------------------


test_that("a bad payload or critical_r is a typed input error", {
  expect_pairing_payload_rejected("cier_psychsyn", syn_matrix(n = 10L))
})

# ---- the observed-pair floor -------------------------------------------------

test_that("the per-respondent observed-pair count is reported beside the score", {
  # `n_pairs` is the pair SET the whole sample discovered; `n_pairs_observed` is how many
  # of it each respondent answered both halves of. Without the second, a correlation over
  # four pairs and one over forty are the same number on the record.
  x <- syn_matrix()
  x[1L, c(1L, 2L, 4L)] <- NA_real_
  out <- score_of("cier_psychsyn", x, control = list(critical_r = 0.6))
  full <- out$diagnostics$n_pairs
  expect_gt(full, 3L)
  expect_length(out$diagnostics$n_pairs_observed, nrow(x))
  expect_lt(out$diagnostics$n_pairs_observed[[1L]], full)
  expect_true(all(out$diagnostics$n_pairs_observed[-1L] == full))
})

test_that("min_pairs raises the floor, defaults to three, and refuses to go below it", {
  # Under random responding a three-pair correlation has sd 0.707 and lands below -0.5
  # about a third of the time, so the under-observed respondents crowd the suspicious tail
  # whatever their effort was. The knob is how a protocol buys that out; the default keeps
  # the published rule.
  x <- syn_matrix(per = 6L)
  x[1L, seq(2L, 18L, by = 2L)] <- NA_real_             # halves most of this row's pairs
  default <- score_of("cier_psychsyn", x, control = list(critical_r = 0.6))
  expect_identical(default$diagnostics$min_pairs, 3L)
  observed <- default$diagnostics$n_pairs_observed[[1L]]
  expect_gte(observed, 3L)
  expect_false(is.na(default$value[[1L]]))
  raised <- score_of("cier_psychsyn", x,
                     control = list(critical_r = 0.6, min_pairs = observed + 1L))
  expect_true(is.na(raised$value[[1L]]))
  expect_match(raised$reason[[1L]], "fewer observed item pairs than")
  # Everyone else is untouched: the floor withdraws respondents, never the column.
  expect_identical(raised$value[-1L], default$value[-1L])
  expect_error(
    score_of("cier_psychsyn", x, control = list(min_pairs = 2L)),
    class = "cier_error_input"
  )
})
