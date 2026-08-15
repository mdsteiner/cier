# Tests that no index result depends on something it must not.
#
# A C/IER score is a statement about one respondent's answers. A cutoff is a statement
# about a sample of such scores. Neither may depend on the ORDER the respondents arrive
# in, on which OTHER respondents happen to be in the file, or on which OTHER indices the
# caller asked for. All three were violable, and none was asserted anywhere:
#
#   T1  row order    -- permuting `responses` moves no value, cutoff or flag, and
#                       permuting a per-respondent administration order WITH it moves none
#                       either. Carrying the order along is not a weakening of T1: an
#                       administration order is a per-respondent fact like a response, so
#                       permuting the responses and leaving the order behind pairs every
#                       row with somebody else's sequence, which is a different data set
#                       rather than a permutation of this one. Leaving it behind is the
#                       assertion that would be wrong, and it is asserted below that it
#                       genuinely moves scores -- so the paired permutation is not passing
#                       vacuously.
#   T2  identity     -- byte-identical respondents get byte-identical scores
#   T3  composition  -- adding or dropping a respondent leaves the row-wise indices
#                       untouched, and leaves the sample-referenced ones untouched too
#                       whenever the added row joins no reference
#   T4  battery      -- which other indices a screen ran moves no index's value or cutoff
#
# plus the mixing helper the battery derives its per-index substreams with, and the
# canonical loading signs the person-fit null is drawn through.
#
# TWO DOCUMENTED EXCEPTIONS, both measured, neither a defect:
#
#   * cier_mahalanobis values drift by ~3e-14 under a row permutation. Its covariance is
#     a sum over rows, and floating-point addition is not associative, so a permuted
#     sample legitimately answers in different last bits. The cutoff (a chi-square
#     quantile) and the flags are still bitwise identical, so nothing a reader acts on
#     moves. Everything else is asserted with identical(), not all.equal().
#   * A genuine reference change IS expected of the sample-referenced indices when a
#     respondent is added. T3 separates that from an RNG shift by construction: with the
#     reference held fixed the same append must leave every score identical.
#
# TODO: common random numbers across contamination arms -- one clean matrix contaminated
# twice at the same seed must reuse the same draws for the cells both arms leave alone,
# so an arm-to-arm difference is the contamination and not the RNG. Needs an API that
# contaminates a supplied matrix (cier_contaminate()); write it when that exists.

# ---- Fixture ----------------------------------------------------------------
# Real BFI responses, wide enough for every index to score. Row names are dropped so a
# permuted score vector compares by value alone.

inv_items <- function(p = 44L) {
  nm <- names(bfi_careless)[seq_len(p)]
  data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
             reverse_keyed = grepl("_R$", nm), max = 5L)
}

inv_matrix <- function(rows = seq_len(120L), p = 44L) {
  x <- as.matrix(bfi_careless[rows, seq_len(p)])
  storage.mode(x) <- "double"
  dimnames(x) <- NULL
  x
}

inv_payloads <- function(n) {
  withr::with_seed(4L, {
    list(seconds = stats::runif(n, 60, 900),
         page_seconds = matrix(stats::runif(n * 4L, 5, 200), nrow = n),
         items_per_page = rep(11L, 4L),
         checks = matrix(sample.int(5L, n * 2L, replace = TRUE), nrow = n),
         pass = list(3L, 3L))
  })
}

inv_rows_payloads <- function(pl, keep) {
  pl$seconds <- pl$seconds[keep]
  pl$page_seconds <- pl$page_seconds[keep, , drop = FALSE]
  pl$checks <- pl$checks[keep, , drop = FALSE]
  pl
}

# Every case the sweep runs, labelled: the method id plus the arguments that make it
# score on this fixture. `critical_r` is relaxed so the two pairing indices find pairs
# here (at the 0.6 default they abstain and the sweep would pass vacuously). Ht appears
# twice -- its default percentile cutoff draws no random numbers, its opt-in Monte-Carlo
# null does, and only the second can be moved by the null's factor structure.
inv_cases <- list(
  cier_longstring = list(),
  cier_irv = list(),
  cier_even_odd = list(),
  cier_personal_reliability = list(),
  cier_psychsyn = list(critical_r = 0.3),
  cier_psychant = list(critical_r = 0.3),
  cier_mahalanobis = list(),
  cier_person_total = list(),
  cier_gnormed = list(),
  cier_ht = list(),
  `cier_ht mc_null` = list(method = "mc_null"),
  cier_autocorrelation = list(),
  cier_lazr = list(),
  cier_total_time = list(),
  cier_page_time = list(),
  cier_attention = list()
)

inv_method <- function(label) sub(" .*$", "", label)

# Indices whose score is a function of that respondent's own row alone. The rest read a
# sample reference: an item-mean profile, a covariance, an item-step popularity, a
# column total, or the correlation matrix pair discovery screens.
inv_row_wise <- c("cier_longstring", "cier_irv", "cier_even_odd",
                  "cier_personal_reliability", "cier_autocorrelation", "cier_lazr",
                  "cier_total_time", "cier_page_time", "cier_attention")

# Indices that read `responses`; the other three read a payload of their own.
inv_reads_responses <- function(label) {
  cier_method_spec(inv_method(label))$payload %in% c("responses", "items")
}

inv_call <- function(label, x, items, payloads) {
  m <- inv_method(label)
  supplied <- c(list(responses = x, items = items), payloads)
  args <- c(unname(supplied[cier_method_payload_args(m)]), inv_cases[[label]])
  if ("seed" %in% names(formals(match.fun(m)))) args$seed <- 1L
  suppressWarnings(suppressMessages(do.call(m, args)))
}

# Every case must score somebody, or a sweep of identical() assertions over two all-NA
# vectors passes without comparing anything. Asserted in each test that sweeps, not once
# at the top: appending and dropping rows is exactly what can push an index into
# wholesale abstention.
inv_expect_live <- function(out) {
  expect_gt(sum(!is.na(out$value)), 0L)
}

# ---- T1: row order ----------------------------------------------------------

test_that("permuting the respondents moves no value, cutoff or flag", {
  x <- inv_matrix()
  items <- inv_items()
  pl <- inv_payloads(nrow(x))
  base <- lapply(names(inv_cases), inv_call, x = x, items = items, payloads = pl)
  names(base) <- names(inv_cases)
  for (label in names(inv_cases)) inv_expect_live(base[[label]])

  perms <- withr::with_seed(20260813L,
                            lapply(seq_len(5L), function(i) sample.int(nrow(x))))
  for (p in perms) {
    back <- order(p)
    xp <- x[p, , drop = FALSE]
    plp <- inv_rows_payloads(pl, p)
    for (label in names(inv_cases)) {
      out <- inv_call(label, xp, items, plp)
      if (identical(label, "cier_mahalanobis")) {
        # Documented exception: cov() sums over rows, so a permuted sample answers in
        # different last bits. Bounded far below anything a reader could act on.
        expect_equal(out$value[back], base[[label]]$value, tolerance = 1e-12)
      } else {
        expect_identical(out$value[back], base[[label]]$value)
      }
      expect_identical(out$cutoff, base[[label]]$cutoff)
      expect_identical(out$flagged[back], base[[label]]$flagged)
    }
  }
})

test_that("permuting the respondents and their administration order moves nothing", {
  # The sequence family reads the matrix a per-respondent order derives, so the invariance
  # has to be asserted on that matrix and not only on `responses`. Two respondents who
  # swap places must carry their own sequences with them and score exactly as before.
  x <- inv_matrix(seq_len(60L), p = 20L)
  items <- inv_items(20L)
  mask <- withr::with_seed(20260814L,
                           t(vapply(seq_len(60L), function(i) sample.int(20L),
                                    integer(20L))))
  presented <- function(responses, order) {
    prepared <- cier_prepare(responses, items, order = order)
    order_presented(prepared$raw, prepared$order)
  }
  base <- presented(x, mask)
  sequence_family <- list(cier_longstring = kernel_longstring,
                          cier_lazr = kernel_lazr,
                          cier_autocorrelation = function(m) {
                            kernel_autocorrelation(m, 1L, 5L, na_rm = TRUE)
                          })
  scored <- lapply(sequence_family, function(f) f(base))
  for (value in scored) expect_gt(sum(!is.na(value)), 0L)

  perms <- withr::with_seed(20260815L,
                            lapply(seq_len(3L), function(i) sample.int(nrow(x))))
  for (p in perms) {
    back <- order(p)
    moved <- presented(x[p, , drop = FALSE], mask[p, , drop = FALSE])
    expect_identical(moved[back, ], base)
    for (nm in names(sequence_family)) {
      expect_identical(sequence_family[[nm]](moved)[back], scored[[nm]], info = nm)
    }
  }
  # And the pairing is what carries it: permuting the responses while leaving the order
  # behind is a different data set, so it must NOT agree. Without this the test above would
  # pass on an implementation that ignored the order entirely.
  stranded <- presented(x[perms[[1L]], , drop = FALSE], mask)
  expect_false(identical(stranded[order(perms[[1L]]), ], base))
})

# ---- T2: identity -----------------------------------------------------------

test_that("byte-identical respondents get byte-identical scores", {
  # A per-respondent random draw filled column-major gives each of these twenty rows a
  # different split, and so a different score, purely from where it sits.
  x0 <- inv_matrix()
  # The first complete row of this fixture is a straightliner, which abstains on every
  # consistency index and would make the sweep vacuous; take the most variable complete
  # row, which every index can score.
  complete <- which(stats::complete.cases(x0))
  donor <- x0[complete[[which.max(matrixStats::rowVars(x0[complete, ]))]], ]
  twins <- matrix(rep(donor, each = 20L), nrow = 20L)
  x <- rbind(x0, twins)
  items <- inv_items()
  pl <- inv_payloads(nrow(x))
  labels <- Filter(inv_reads_responses, names(inv_cases))
  for (label in labels) {
    v <- inv_call(label, x, items, pl)$value[(nrow(x0) + 1L):nrow(x)]
    expect_false(is.na(v[[1L]]))                 # the twin is scored, not abstained
    expect_identical(v, rep(v[[1L]], 20L))
  }
})

# ---- T3: sample composition -------------------------------------------------

test_that("appending a respondent leaves every row-wise score identical", {
  x <- inv_matrix()
  extra <- inv_matrix(rows = 200L)               # a real respondent from outside
  items <- inv_items()
  pl <- inv_payloads(nrow(x) + 1L)
  base_pl <- inv_rows_payloads(pl, seq_len(nrow(x)))
  keep <- seq_len(nrow(x))
  for (label in names(inv_cases)) {
    # A sample-referenced index is expected to move here; the test below is the one
    # that pins it. Skipping early also spares two Monte-Carlo nulls per run.
    if (!inv_method(label) %in% inv_row_wise) next
    base <- inv_call(label, x, items, base_pl)
    inv_expect_live(base)
    plus <- inv_call(label, rbind(x, extra), items, pl)$value[keep]
    expect_identical(plus, base$value)
  }
})

test_that("dropping a respondent leaves every row-wise score identical", {
  x <- inv_matrix()
  items <- inv_items()
  pl <- inv_payloads(nrow(x))
  keep <- seq_len(nrow(x))[-1L]
  for (label in names(inv_cases)) {
    if (!inv_method(label) %in% inv_row_wise) next
    full <- inv_call(label, x, items, pl)
    inv_expect_live(full)
    less <- inv_call(label, x[keep, , drop = FALSE], items,
                     inv_rows_payloads(pl, keep))$value
    expect_identical(less, full$value[keep])
  }
})

test_that("with the reference held fixed, appending moves no score at all", {
  # This is what separates a reference change from an RNG shift. The appended
  # respondent answered nothing, so it joins no item-mean profile, no covariance, no
  # item-step popularity and no pairing correlation -- every reference is the one the
  # base call used. Any surviving difference would therefore be the random draws
  # moving, which is exactly what must not happen.
  x <- inv_matrix()
  items <- inv_items()
  pl <- inv_payloads(nrow(x))
  na_pl <- pl
  na_pl$seconds <- c(pl$seconds, NA_real_)
  na_pl$page_seconds <- rbind(pl$page_seconds, NA_real_)
  na_pl$checks <- rbind(pl$checks, NA_integer_)
  x_na <- rbind(x, NA_real_)
  keep <- seq_len(nrow(x))
  for (label in names(inv_cases)) {
    base <- inv_call(label, x, items, pl)
    inv_expect_live(base)
    plus <- inv_call(label, x_na, items, na_pl)$value[keep]
    expect_identical(plus, base$value)
  }
})

# ---- T4: battery composition ------------------------------------------------

test_that("which other indices ran moves no index's value or cutoff", {
  # Off one sequential stream, dropping a random member shifts every later member's
  # draws: the same data, the same seed and the same package version answer differently
  # because of what else was asked for.
  x <- inv_matrix()
  items <- inv_items()
  # Ht opted into its Monte-Carlo null (the second seeded cutoff path), and the pairing
  # indices relaxed so they find pairs here -- at the 0.6 default they abstain wholesale
  # on this data and would be compared all-NA to all-NA.
  ctl <- list(cier_ht = list(method = "mc_null"),
              cier_psychsyn = list(critical_r = 0.3),
              cier_psychant = list(critical_r = 0.3))
  screen <- function(methods = NULL) {
    keys <- if (is.null(methods)) names(ctl) else intersect(names(ctl), methods)
    suppressWarnings(suppressMessages(
      cier_screen(x, items, seed = 1L, methods = methods, control = ctl[keys])
    ))
  }
  full <- screen()
  # Each drop set must leave a SEEDED member behind, or the comparison is between indices
  # that never draw and the substream contract is untested.
  seeded <- c("cier_personal_reliability", "cier_gnormed", "cier_ht")
  for (drop in list("cier_personal_reliability",
                    c("cier_personal_reliability", "cier_irv"),
                    setdiff(full$methods, c("cier_gnormed", "cier_ht")))) {
    kept <- setdiff(full$methods, drop)
    narrow <- screen(kept)
    shared <- intersect(full$methods, narrow$methods)
    expect_gt(length(intersect(shared, seeded)), 0L)
    for (m in shared) {
      # A wholesale-abstaining index would compare all-NA to all-NA and assert nothing.
      expect_gt(sum(!is.na(full$indices[[m]]$value)), 0L)
      expect_identical(narrow$indices[[m]]$value, full$indices[[m]]$value)
      expect_identical(narrow$indices[[m]]$cutoff, full$indices[[m]]$cutoff)
    }
  }
})

test_that("a battery member matches the same index called on its own", {
  # The substream is a function of (seed, method id) alone, so a caller can reproduce
  # any member outside the battery without knowing what else ran.
  x <- inv_matrix()
  items <- inv_items()
  sc <- suppressWarnings(suppressMessages(cier_screen(x, items, seed = 1L)))
  direct <- suppressWarnings(suppressMessages(
    cier_gnormed(x, items, seed = derive_stream_seed(1L, "cier_gnormed"))
  ))
  expect_identical(direct$value, sc$indices$cier_gnormed$value)
  expect_identical(direct$cutoff, sc$indices$cier_gnormed$cutoff)
})

test_that("an explicit control seed still wins over the derived substream", {
  x <- inv_matrix()
  items <- inv_items()
  sc <- suppressWarnings(suppressMessages(
    cier_screen(x, items, seed = 1L,
                control = list(cier_gnormed = list(seed = 99L)))
  ))
  direct <- suppressWarnings(suppressMessages(cier_gnormed(x, items, seed = 99L)))
  expect_identical(sc$indices$cier_gnormed$cutoff, direct$cutoff)
})

# ---- The mixing helper ------------------------------------------------------

test_that("every index that can draw random numbers takes a seed", {
  # splice_stream_seeds() reaches an index only through a `seed` argument, and skips one
  # without it SILENTLY. An index that starts drawing without a `seed` would fall back
  # onto the battery's single sequential stream, and every test above would stay green.
  # Both halves of the set are pinned: the intrinsically random indices by name, and the
  # cutoff side derived from the registry, so a selector marked `seeded` cannot be
  # attached to a seedless index without failing here.
  specs <- cier_method_specs()
  takes_seed <- specs$method[vapply(specs$method, function(m) {
    "seed" %in% names(formals(match.fun(m)))
  }, logical(1L))]
  expect_setequal(takes_seed, c("cier_personal_reliability", "cier_gnormed", "cier_ht"))
  cuts <- cier_cutoff_specs()
  seeded_selectors <- cuts$method[cuts$seeded]
  expect_gt(length(seeded_selectors), 0L)
  for (m in specs$method) {
    admissible <- index_cutoff_methods(cier_method_spec(m))
    if (any(seeded_selectors %in% admissible)) {
      expect_true(m %in% takes_seed)
    }
  }
})

test_that("derive_stream_seed is total over the registry's method ids", {
  # An earlier proposal, bitwXor(seed, sum(bytes * 2654435761)), returns NA for EVERY
  # input: the sum leaves integer range before the xor, and bitwXor() coerces. A
  # substream helper that returns NA silently reseeds from entropy, so totality over
  # the ids actually in use is the property to pin.
  ids <- cier_method_specs()$method
  seeds <- c(-2147483647L, -65536L, -1L, 0L, 1L, 42L, 65535L, 65536L, 2147483647L)
  for (s in seeds) {
    v <- vapply(ids, function(k) derive_stream_seed(s, k), numeric(1L))
    expect_false(anyNA(v))
    expect_true(all(is.finite(v)))
    expect_identical(v, round(v))                       # whole numbers
    expect_true(all(v >= 1 & v <= .Machine$integer.max))
    expect_length(unique(v), length(ids))               # one substream per index
  }
})

test_that("derive_stream_seed is pure and independent of call order", {
  a <- withr::with_seed(1L, derive_stream_seed(7L, "cier_gnormed"))
  b <- withr::with_seed(2L, {
    invisible(runif(10L))
    invisible(derive_stream_seed(7L, "cier_ht"))
    derive_stream_seed(7L, "cier_gnormed")
  })
  expect_identical(a, b)
  # It draws nothing itself: the ambient stream is where it was.
  withr::with_seed(3L, {
    before <- get(".Random.seed", envir = globalenv())
    invisible(derive_stream_seed(7L, "cier_gnormed"))
    expect_identical(get(".Random.seed", envir = globalenv()), before)
  })
  expect_false(identical(derive_stream_seed(7L, "cier_gnormed"),
                         derive_stream_seed(8L, "cier_gnormed")))
})

test_that("mul32 and xor32 stay exact past the integer range", {
  # Independent oracle: while a * b stays under 2^53 the plain double product is exact,
  # so the 16-bit split must agree with it -- checked with operands well above 2^31,
  # where an integer implementation would already have overflowed.
  for (ab in list(c(4294967295, 3), c(2166136261, 255), c(3000000000, 65537),
                  c(4294967295, 1048575))) {
    expect_lt(ab[[1L]] * ab[[2L]], 2^53)
    expect_identical(mul32(ab[[1L]], ab[[2L]]),
                     (ab[[1L]] * ab[[2L]]) %% 4294967296)
  }
  # Past 2^53 there is no exact double to compare against, so the two cases with a
  # closed form: (2^32 - 1)^2 = 2^64 - 2^33 + 1, and 2^32 - 1 is its own zero divisor
  # under xor.
  expect_identical(mul32(4294967295, 4294967295), 1)
  expect_identical(xor32(4294967295, 4294967295), 0)
  expect_identical(xor32(4294967295, 0), 4294967295)
  expect_identical(xor32(2863311530, 1431655765), 4294967295)  # 0xAAAA.. ^ 0x5555..
  # Below 2^31 the base primitive is available and must agree.
  expect_identical(xor32(12345, 6789), as.double(bitwXor(12345L, 6789L)))
  expect_true(is.na(suppressWarnings(bitwXor(4294967295, 1))))  # why xor32 exists
  # Total: an out-of-range operand wraps into [0, 2^32) rather than leaking a negative
  # or oversized value out of a bitwise operation.
  for (v in list(xor32(-1, 0), mul32(-1, 3), xor32(2^33 + 5, 0), mul32(2^32, 7))) {
    expect_true(v >= 0 && v < 4294967296)
  }
})

# ---- Canonical loading signs ------------------------------------------------

test_that("the null's factor structure carries a canonical sign per column", {
  # An eigenvector is fixed only up to sign; without the canonicalisation LAPACK's
  # choice leaks the input's last bits into the null. This fixture's raw decomposition
  # returns negative-leading columns, so the post-condition is not vacuous.
  x <- inv_matrix(rows = seq_len(nrow(bfi_careless)))
  items <- inv_items()
  z <- kernel_gnormed(apply_split_half_keying(x, items), 5L, rep(1L, 44L),
                      rlang::current_env())$z
  loadings <- personfit_model_fit(z, 5L)$loadings
  expect_gt(ncol(loadings), 0L)
  lead <- apply(abs(loadings), 2L, which.max)
  expect_true(all(loadings[cbind(lead, seq_len(ncol(loadings)))] > 0))
})

test_that("a permuted sample gives the same person-fit Monte-Carlo cutoff", {
  # Measured on this fixture before the canonicalisation: the sign flipped in 9 of 15
  # permutations, giving three distinct gnormed cutoffs and three distinct Ht ones. The
  # scores were already exactly invariant; only the cutoff moved. Swept over several
  # permutations because the flip is intermittent.
  x <- inv_matrix(rows = seq_len(nrow(bfi_careless)))
  items <- inv_items()
  q <- function(e) suppressWarnings(suppressMessages(e))
  g0 <- q(cier_gnormed(x, items, seed = 1L))
  h0 <- q(cier_ht(x, items, method = "mc_null", seed = 1L))
  perms <- withr::with_seed(99L,
                            lapply(seq_len(6L), function(i) sample.int(nrow(x))))
  for (p in perms) {
    back <- order(p)
    xp <- x[p, , drop = FALSE]
    g <- q(cier_gnormed(xp, items, seed = 1L))
    h <- q(cier_ht(xp, items, method = "mc_null", seed = 1L))
    expect_identical(g$value[back], g0$value)
    expect_identical(g$cutoff, g0$cutoff)
    expect_identical(h$value[back], h0$value)
    expect_identical(h$cutoff, h0$cutoff)
  }
})
