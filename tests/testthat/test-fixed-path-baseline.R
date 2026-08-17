# The fixed path, frozen.
#
# `order` is optional, and a caller who declares none must pay nothing for the machinery
# that exists for the callers who do: the accessor hands the kernels `$raw` itself, so no
# index and no seeded draw may answer differently than it did before the layer existed.
# That is not provable from the layer's own tests -- each of those declares an order -- so
# the fixed path is pinned here instead, on the bundled battery, index by index.
#
# The digests are a RECORD, not a target. A deliberate change to a statistic moves one of
# them, and the fix is to re-record that line and say which index moved and why. What must
# never happen is the whole column moving at once, which is what a fixed path that quietly
# started routing through the order layer would look like.
#
# Rounded to 7 significant digits before hashing: full precision is not portable, since
# exp()'s last bits differ between CPU architectures.

fp_items <- function() {
  nm <- names(bfi_careless)[1:44]
  data.frame(scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
             reverse_keyed = grepl("_R$", nm), max = 5L)
}

# The bundled battery ships no timings, so the two timing indices take a deterministic
# synthetic payload. What is frozen there is the scorer, never a fact about the data.
fp_seconds <- function(n) 60 + (seq_len(n) * 37L) %% 900L

fp_pages <- function(secs) cbind(secs / 4, secs / 8, secs / 4, secs * 3 / 8)

fp_digest <- function(v) rlang::hash(round(as.numeric(v), 7L))

# One digest per index, on the whole bundled battery with no order declared.
fp_expected <- c(
  cier_longstring           = "46bd9bcf56af4f425cacc5cfa973246a",
  cier_irv                  = "eab05d9952755a3b2c442f4029d9ebc8",
  cier_even_odd             = "0d55687cb0c58ca3938167f1689d02d4",
  cier_personal_reliability = "169c7cd81a0ce777b7d89ba1e8d4b424",
  cier_psychsyn             = "84b3cce1ecd6204900d5d83ae9fbdc39",
  cier_psychant             = "49360b5616ed4f28f0fd0a14a27fef13",
  cier_mahalanobis          = "17530aa9694e19de77ab9f5b6e9b01ef",
  cier_person_total         = "3d1d46f382ff976a5a683c8c05aefdb0",
  cier_gnormed              = "bc5277fa58833777cb185129acc53b92",
  cier_ht                   = "0540174ba149e94e71218bda55295b4e",
  cier_autocorrelation      = "072bd92db0b8adeca089c20c2d9fde82",
  cier_lazr                 = "d8b819ef493f46517af347dc176cafa6",
  cier_total_time           = "66e3b8b319d01d759bda0510613dbed4",
  cier_page_time            = "51877afeeba8f98106f5cb0f1fc67dc4"
)

# How many respondents each index declines to score here. Beside the digest because a
# digest alone cannot say WHICH way a column moved, and wholesale abstention is the most
# likely single failure -- an all-NA column hashes perfectly happily.
fp_expected_na <- c(cier_longstring = 0L, cier_irv = 0L, cier_even_odd = 19L,
                    cier_personal_reliability = 17L, cier_psychsyn = 18L,
                    cier_psychant = 23L, cier_mahalanobis = 0L,
                    cier_person_total = 18L, cier_gnormed = 0L, cier_ht = 17L,
                    cier_autocorrelation = 0L, cier_lazr = 0L,
                    cier_total_time = 0L, cier_page_time = 0L)

# The digests are pinned to the WHOLE bundled battery, so the battery is not an argument:
# a subset would move every one of them and read as fourteen scorers regressing at once.
fp_scores <- function(methods = names(fp_expected)) {
  x <- bfi_careless[, 1:44]
  secs <- fp_seconds(nrow(x))
  control <- list(cier_personal_reliability = list(seed = 7L),
                  cier_psychsyn = list(critical_r = 0.4),
                  cier_psychant = list(critical_r = 0.4))
  suppressWarnings(suppressMessages(cier_score(
    x, fp_items(), methods = methods,
    seconds = secs, page_seconds = fp_pages(secs), items_per_page = rep(11L, 4L),
    control = control[intersect(names(control), methods)]
  )))
}

test_that("with no order declared every index returns the value it always has", {
  out <- fp_scores()
  for (m in names(fp_expected)) {
    v <- out$value[, m]
    expect_identical(fp_digest(v), fp_expected[[m]], info = m)
    expect_identical(sum(is.na(v)), fp_expected_na[[m]], info = m)
  }
})

test_that("declaring the sequence the columns are already in changes nothing", {
  # The identity order is the fixed state written out, so it must reach the same numbers
  # through the layer as the fixed path reaches around it. This is the leg that says the
  # two paths agree rather than merely that the default one is unchanged.
  x <- bfi_careless[, 1:44]
  identity_order <- seq_len(44L)
  through <- suppressWarnings(suppressMessages(cier_score(
    cier_prepare(x, fp_items(), order = identity_order),
    methods = c("cier_longstring", "cier_autocorrelation", "cier_lazr", "cier_irv")
  )))
  around <- suppressWarnings(suppressMessages(cier_score(
    x, fp_items(),
    methods = c("cier_longstring", "cier_autocorrelation", "cier_lazr", "cier_irv")
  )))
  expect_identical(through$value, around$value)
  expect_identical(through$reason, around$reason)
})

test_that("a seeded simulator run is the same run with no order declared and with a fixed one", {
  # The simulator draws its layout on its own substream, so declaring the fixed state
  # must consume nothing and move nothing -- while a RANDOMISED layout must move the
  # planted cells, or the substream would be inert rather than independent.
  items <- data.frame(scale = rep(c("E", "A"), each = 3L), reverse_keyed = FALSE, max = 5L)
  args <- list(14L, items, prevalence = 0.5, seed = 314L)
  bare <- do.call(cier_simulate, args)
  fixed <- do.call(cier_simulate, c(args, list(order = "fixed")))
  expect_identical(bare$responses, fixed$responses)
  expect_identical(bare$truth, fixed$truth)
  randomised <- do.call(cier_simulate,
                        c(args, list(order = list(rule = "permute",
                                                  per = "respondent"))))
  expect_false(identical(bare$responses, randomised$responses))
})

test_that("the frozen digests fail on a score that moved by one respondent", {
  # Mutation: move a single respondent's LongString score by one item. If the digest were
  # taken over anything coarser than the whole vector -- a summary, a rounded mean, the
  # first few rows -- this would pass and the pin would be decorative.
  mutant <- fp_scores("cier_longstring")$value[, 1L]
  expect_identical(fp_digest(mutant), fp_expected[["cier_longstring"]])
  mutant[[7L]] <- mutant[[7L]] + 1
  expect_false(identical(fp_digest(mutant), fp_expected[["cier_longstring"]]))
})
