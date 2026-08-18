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
# The last section is the same rule one level up: a SEEDED CALL owns its draws. It must
# take them from nowhere but its own seed, give them back untouched, and give two arms of
# one contrast the same ones -- so an arm-to-arm difference is the contamination and not
# the random numbers.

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

# Every case the sweep runs: the method id plus the per-method arguments that make it
# score on this fixture. `critical_r` is relaxed so the two pairing indices find pairs
# here (at the 0.6 default they abstain and the sweep would pass vacuously).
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
  cier_autocorrelation = list(),
  cier_lazr = list(),
  cier_total_time = list(),
  cier_page_time = list()
)

inv_method <- function(label) label

# Indices whose score is a function of that respondent's own row alone. The rest read a
# sample reference: an item-mean profile, a covariance, an item-step popularity, a
# column total, or the correlation matrix pair discovery screens.
inv_row_wise <- c("cier_longstring", "cier_irv", "cier_even_odd",
                  "cier_personal_reliability", "cier_autocorrelation", "cier_lazr",
                  "cier_total_time", "cier_page_time")

# Indices that read `responses`; the other two read a payload of their own.
inv_reads_responses <- function(label) {
  cier_method_spec(inv_method(label))$payload %in% c("responses", "items")
}

# One method scored through the verb, with its own substream seed where it takes one.
inv_call <- function(label, x, items, payloads) {
  m <- inv_method(label)
  ctl <- inv_cases[[label]]
  if ("seed" %in% names(formals(method_scorer(m)))) ctl$seed <- 1L
  out <- suppressWarnings(suppressMessages(cier_score(
    x, items, methods = m,
    control = if (length(ctl)) stats::setNames(list(ctl), m) else list(),
    seconds = payloads$seconds, page_seconds = payloads$page_seconds,
    items_per_page = payloads$items_per_page
  )))
  list(value = unname(out$value[, 1L]), reason = unname(out$reason[, 1L]))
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
      expect_identical(out$reason[back], base[[label]]$reason)
    }
  }
})

test_that("permuting the respondents moves no CUTOFF, no status and no flag", {
  # The sweep above compares values and reasons, which leaves the cut itself unasserted --
  # and the cut now reads sample-referenced quantities the score does not: an attainable
  # range taken as a maximum or a minimum over respondents, and a tie mass counted at the
  # threshold. All of those are permutation-invariant by construction; this is what says so.
  x <- inv_matrix()
  items <- inv_items()
  methods <- c("cier_longstring", "cier_irv", "cier_mahalanobis")
  cut_all <- function(m) {
    scores <- suppressWarnings(cier_score(m, items, methods = methods))
    cuts <- suppressWarnings(cier_find_cutoff(scores))
    keep <- c("column", "selector", "direction", "cutoff", "status", "reason",
              "rate", "n_scored", "n_flagged", "n_tied")
    rows <- cuts$cutoffs[order(cuts$cutoffs$column, cuts$cutoffs$selector,
                               cuts$cutoffs$direction), keep, drop = FALSE]
    rownames(rows) <- NULL
    list(rows = rows, flag = suppressWarnings(cier_flag(scores, cuts,
                                                        selector = "percentile"))$flag)
  }
  base <- cut_all(x)
  expect_gt(sum(!is.na(base$rows$cutoff)), 0L)
  # The range veto is live on this fixture, so what follows tests it rather than skipping
  # past it: a fence beyond the attainable maximum keeps its cut and takes the marker, and
  # both the marker and the zero burden must survive a permutation.
  expect_true(any(base$rows$status == "fence_beyond_support"))

  perms <- withr::with_seed(20260817L,
                            lapply(seq_len(4L), function(i) sample.int(nrow(x))))
  for (p in perms) {
    out <- cut_all(x[p, , drop = FALSE])
    # Mahalanobis's own documented drift reaches its percentile cut, so the numeric column
    # is compared at the same tolerance its values are; everything else is exact.
    md <- out$rows$column == "cier_mahalanobis"
    expect_equal(out$rows$cutoff[md], base$rows$cutoff[md], tolerance = 1e-12)
    expect_identical(out$rows[!md, ], base$rows[!md, ])
    expect_identical(out$rows[, setdiff(names(out$rows), "cutoff")],
                     base$rows[, setdiff(names(base$rows), "cutoff")])
    expect_identical(out$flag[order(p), , drop = FALSE], base$flag)
  }
})

test_that("permuting the respondents moves nothing at scale resolution either", {
  # The invariant is about the RESULT, not about one resolution of it. A within-scale call
  # cuts a different block of columns for every unit, and a unit built from anything
  # row-dependent -- dropping empty rows per scale, say -- would move a score under a
  # permutation while every survey-level assertion above still passed.
  x <- inv_matrix(seq_len(60L), p = 20L)
  items <- inv_items(20L)
  scale_call <- function(responses) {
    out <- suppressWarnings(suppressMessages(
      cier_score(responses, items, by = "scale", seed = 1L)
    ))
    list(value = unname(out$value), reason = unname(out$reason),
         columns = out$methods$column)
  }
  base <- scale_call(x)
  expect_gt(sum(!is.na(base$value)), 0L)

  perms <- withr::with_seed(20260816L,
                            lapply(seq_len(3L), function(i) sample.int(nrow(x))))
  for (p in perms) {
    out <- scale_call(x[p, , drop = FALSE])
    expect_identical(out$columns, base$columns)
    md <- base$columns == "cier_mahalanobis" |
      startsWith(base$columns, "cier_mahalanobis@")
    # The one documented exception: cov() sums over rows, so a permuted sample answers in
    # different last bits. Everything else is bit-identical.
    expect_equal(out$value[order(p), md, drop = FALSE],
                 base$value[, md, drop = FALSE], tolerance = 1e-12)
    expect_identical(out$value[order(p), !md, drop = FALSE],
                     base$value[, !md, drop = FALSE])
    expect_identical(out$reason[order(p), , drop = FALSE], base$reason)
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
                          cier_lazr = function(m) kernel_lazr(m)$value,
                          cier_autocorrelation = function(m) {
                            kernel_autocorrelation(m, 1L, 5L, na_rm = TRUE)
                          })
  scored <- lapply(sequence_family, function(f) f(base))
  for (value in scored) expect_gt(sum(!is.na(value)), 0L)
  # Laz.R's two per-respondent diagnostics travel with the score and are read the same way,
  # so they carry the same obligation.
  base_diagnostics <- kernel_lazr(base)[c("concentration", "anchors_used")]

  perms <- withr::with_seed(20260815L,
                            lapply(seq_len(3L), function(i) sample.int(nrow(x))))
  for (p in perms) {
    back <- order(p)
    moved <- presented(x[p, , drop = FALSE], mask[p, , drop = FALSE])
    expect_identical(moved[back, ], base)
    for (nm in names(sequence_family)) {
      expect_identical(sequence_family[[nm]](moved)[back], scored[[nm]], info = nm)
    }
    expect_identical(lapply(kernel_lazr(moved)[c("concentration", "anchors_used")],
                            function(v) v[back]),
                     base_diagnostics)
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

# ---- T4: which other methods were asked for ---------------------------------

test_that("which other methods were scored moves no method's values", {
  # Off one sequential stream, dropping a random member shifts every later member's
  # draws: the same data, the same seed and the same package version answer differently
  # because of what else was asked for.
  x <- inv_matrix()
  items <- inv_items()
  # The pairing indices are relaxed so they find pairs here -- at the 0.6 default they
  # abstain wholesale on this data and would be compared all-NA to all-NA.
  ctl <- list(cier_psychsyn = list(critical_r = 0.3),
              cier_psychant = list(critical_r = 0.3))
  scored <- function(methods) {
    keys <- intersect(names(ctl), methods)
    suppressWarnings(suppressMessages(
      cier_score(x, items, methods = methods, seed = 1L, control = ctl[keys])
    ))
  }
  all_methods <- setdiff(cier_method_specs()$method,
                         c("cier_total_time", "cier_page_time"))
  full <- scored(all_methods)
  # Each drop set must leave a SEEDED member behind, or the comparison is between methods
  # that never draw and the substream contract is untested.
  seeded <- "cier_personal_reliability"
  for (drop in list("cier_irv",
                    c("cier_irv", "cier_longstring"),
                    setdiff(all_methods, c("cier_personal_reliability", "cier_gnormed")))) {
    kept <- setdiff(all_methods, drop)
    narrow <- scored(kept)
    shared <- intersect(colnames(full$value), colnames(narrow$value))
    expect_gt(length(intersect(shared, seeded)), 0L)
    for (m in shared) {
      # A wholesale-abstaining index would compare all-NA to all-NA and assert nothing.
      expect_gt(sum(!is.na(full$value[, m])), 0L)
      expect_identical(narrow$value[, m], full$value[, m])
    }
  }
})

test_that("a scored method matches the same method scored on its own", {
  # The substream is a function of (seed, method id) alone, so a caller can reproduce
  # any column outside the call without knowing what else was scored.
  x <- inv_matrix()
  items <- inv_items()
  many <- suppressWarnings(suppressMessages(cier_score(x, items, seed = 1L)))
  for (m in c("cier_personal_reliability", "cier_gnormed")) {
    one <- suppressWarnings(suppressMessages(
      cier_score(x, items, methods = m, seed = 1L)
    ))
    expect_gt(sum(!is.na(one$value[, 1L])), 0L)
    expect_identical(one$value[, 1L], many$value[, m])
  }
})

# ---- The mixing helper ------------------------------------------------------

test_that("every index that can draw random numbers takes a seed", {
  # splice_stream_seeds() reaches a method only through a `seed` argument, and skips one
  # without it SILENTLY. A scorer that started drawing without a `seed` would fall back
  # onto the call's single sequential stream, and every test above would stay green.
  specs <- cier_method_specs()
  takes_seed <- specs$method[vapply(specs$method, function(m) {
    "seed" %in% names(formals(method_scorer(m)))
  }, logical(1L))]
  # Three scorers can draw, for two different reasons. The resampled split-half draws to
  # produce its SCORES. The two person-fit indices draw to produce their Monte-Carlo NULL --
  # the reference sample `mc_null` cuts against, which only the owning index can simulate, so
  # it is generated here and travels on the record as a diagnostic. That is why their seeds
  # belong to the scorer even though the cut is a separate decision: the cutting layer then
  # bags a quantile of the null under its own seed, so the two draws are seeded in the two
  # places they happen.
  expect_setequal(takes_seed, c("cier_personal_reliability", "cier_gnormed", "cier_ht"))
  # And the null is OFF unless asked for, so the default scoring path still draws only for
  # the split-half: a person-fit seed that started mattering by default would make every
  # seeded output move.
  for (m in c("cier_gnormed", "cier_ht")) {
    expect_identical(formals(method_scorer(m))$null_reps, 0L, info = m)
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

# ---- A seeded call owns its draws --------------------------------------------

# Every exported verb that takes a seed, with the arguments that make it draw. The list is
# checked against the namespace below, so a verb that acquires a seed later joins the sweep
# instead of being silently left out of it.
inv_seeded_calls <- function() {
  x <- inv_matrix(seq_len(60L), p = 20L)
  items <- inv_items(20L)
  sim_items <- data.frame(scale = rep(c("E", "A"), each = 3L), reverse_keyed = FALSE,
                          max = 5L)
  list(
    cier_score = function(seed) {
      suppressWarnings(suppressMessages(
        cier_score(x, items, methods = "cier_personal_reliability", seed = seed)
      ))$value
    },
    cier_simulate = function(seed) {
      cier_simulate(14L, sim_items, prevalence = 0.5, seed = seed)$responses
    },
    cier_contaminate = function(seed) {
      cier_contaminate(x, items, prevalence = 0.3, mechanism = "random",
                       extent = "sustained", seed = seed)$responses
    },
    # Only `mc_null` draws in the cutting layer, and only against a null the index was asked
    # to simulate -- so the call has to ask for one, or this entry would be seeded-but-inert
    # and pass every assertion below by drawing nothing.
    cier_find_cutoff = function(seed) {
      scores <- suppressWarnings(suppressMessages(
        cier_score(x, items, methods = "cier_gnormed", seed = 1L,
                   control = list(cier_gnormed = list(null_reps = 200L)))
      ))
      suppressWarnings(
        cier_find_cutoff(scores, method = "mc_null", seed = seed)
      )$cutoffs$cutoff
    }
  )
}

test_that("the sweep covers every exported verb that takes a seed", {
  # splice_stream_seeds() reaches a scorer only through a `seed` argument and skips one
  # without it silently; the same is true one level up of a verb that starts drawing. A
  # verb missing from this list would pass every assertion below by not being made.
  exported <- getNamespaceExports("cier")
  takes_seed <- Filter(function(nm) {
    f <- get(nm, envir = asNamespace("cier"))
    is.function(f) && "seed" %in% names(formals(f))
  }, exported)
  expect_setequal(takes_seed, names(inv_seeded_calls()))
})

test_that("a seeded verb reproduces bytewise and hands the caller's stream back", {
  calls <- inv_seeded_calls()
  for (nm in names(calls)) {
    call <- calls[[nm]]
    withr::with_seed(123L, {
      before <- get(".Random.seed", envir = globalenv())
      first <- call(20260817L)
      expect_identical(get(".Random.seed", envir = globalenv()), before, info = nm)
      # Reproducible from the seed alone, and INDEPENDENT of where the caller's stream
      # stood: a verb reading the ambient state as well as its seed would pass a plain
      # "same seed twice" test and fail this one.
      invisible(stats::runif(17L))
      expect_identical(call(20260817L), first, info = nm)
    })
    expect_identical(withr::with_seed(7L, call(20260817L)),
                     withr::with_seed(8L, call(20260817L)), info = nm)
    expect_false(identical(call(20260817L), call(20260818L)), info = nm)
  }
})

test_that("dropping the seed is what advances the caller's stream", {
  # Mutation, and the control the assertion above needs: a NULL seed is a documented
  # pass-through, so it DOES move the ambient state. Without this, "the stream did not
  # move" would also pass on a verb that never drew a random number at all.
  calls <- inv_seeded_calls()
  for (nm in names(calls)) {
    call <- calls[[nm]]
    withr::with_seed(123L, {
      before <- get(".Random.seed", envir = globalenv())
      invisible(suppressWarnings(suppressMessages(call(NULL))))
      expect_false(identical(get(".Random.seed", envir = globalenv()), before), info = nm)
    })
  }
})

test_that("arms of one contrast share their draws outside what they contaminated", {
  # Common random numbers, made structural rather than argued. The arms of one call are
  # built from one clean copy against one careless set and one set of onsets, and outside
  # the cells the mechanisms ran on every arm IS that clean copy, byte for byte. So an
  # arm-to-arm difference sits inside the contamination and nowhere else, which is what
  # lets the arms be compared at all.
  x <- inv_matrix(seq_len(60L), p = 20L)
  items <- inv_items(20L)
  crossed <- suppressMessages(cier_contaminate(
    x, items, prevalence = 0.3, mechanism = c("random", "straightline"),
    extent = "sustained", order = list(columns = NULL,
                                       shuffled = list(rule = "permute",
                                                       per = "respondent")),
    seed = 20260817L
  ))
  truth <- contamination_truth(crossed)
  arms <- truth$arms
  expect_length(arms, 4L)
  touched <- Reduce(`|`, lapply(arms, `[[`, "applied"))
  expect_gt(sum(touched), 0L)
  expect_lt(sum(touched), length(touched))
  for (arm in crossed$arms) {
    expect_identical(arm$responses[!touched], truth$clean[!touched])
  }
  # The spine is one object for all four: the same rows, the same onsets, and therefore the
  # same realised extent in every arm. What moves is which columns the run landed on.
  expect_length(unique(lapply(arms, `[[`, "e_person")), 1L)
  expect_length(unique(vapply(arms, function(a) sum(a$applied), integer(1L))), 1L)
  # Non-vacuous: the arms genuinely differ where they contaminated.
  planted <- lapply(crossed$arms, function(a) a$responses[touched])
  expect_gt(length(unique(planted)), 1L)
})

test_that("the shared-draw claim fails on one cell neither arm contaminated", {
  # Mutation: move a single cell of one arm outside every applied mask. It is the failure
  # the claim exists to exclude -- an arm that redrew something it never planted -- and it
  # is invisible in the applied masks, the onsets and the digest, all of which still agree.
  x <- inv_matrix(seq_len(60L), p = 20L)
  items <- inv_items(20L)
  crossed <- suppressMessages(cier_contaminate(
    x, items, prevalence = 0.3, mechanism = c("random", "straightline"),
    extent = "sustained", seed = 20260817L
  ))
  truth <- contamination_truth(crossed)
  touched <- Reduce(`|`, lapply(truth$arms, `[[`, "applied"))
  mutant <- crossed$arms[[1L]]$responses
  at <- which(!touched)[[1L]]
  mutant[[at]] <- mutant[[at]] %% 5 + 1
  expect_false(identical(mutant[!touched], truth$clean[!touched]))
})
