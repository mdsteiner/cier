# Shared fixtures for the split-half consistency index tests (cier_even_odd,
# cier_personal_reliability). Both score within-scale item halves, so they share the
# scale-blocked items builder, an independent block-index helper (the oracles need it
# but must not borrow scale_block_indices()), and a reverse-scorer. rand_matrix()
# stays local to each test file -- that name is reused with different defaults across
# other index tests, so a global definition would mislead.

# Scale-blocked `items`: `n_scales` scales of `per_scale` items. `reverse_keyed`
# defaults to alternating; pass FALSE for analytic / parity fixtures that isolate the
# correlation math from reverse-scoring.
blocked_items <- function(n_scales = 3L, per_scale = 4L, max = 5L,
                          reverse_keyed = NULL) {
  scale <- rep(LETTERS[seq_len(n_scales)], each = per_scale)
  if (is.null(reverse_keyed)) {
    reverse_keyed <- rep(c(FALSE, TRUE), length.out = length(scale))
  }
  data.frame(scale = scale, reverse_keyed = reverse_keyed,
             max = max, stringsAsFactors = FALSE)
}

# Build the scale blocks INDEPENDENTLY of production (the oracles need them but must
# not borrow scale_block_indices()).
blocks_from_scale <- function(items) {
  uniq <- unique(items$scale)
  lapply(uniq, function(s) which(items$scale == s))
}

# Independently reverse-score (min + max) - x on reverse items; fixtures here are
# 1-based, so the reflection is (1 + max) - x.
prescore <- function(x, items) {
  rk <- items$reverse_keyed
  x[, rk] <- (items$max[rk] + 1L) - x[, rk]
  x
}

# Shared input-validation contract for the split-half consistency indices
# (cier_even_odd, cier_personal_reliability): both reject the same bad scale structure
# A malformed `items` frame or response payload is a typed input error, fired before any
# scoring. Each test passes its own method id; the fixtures are built inline and any
# valid-shaped numeric matrix reaches the error paths under test.
#
# The single-scale case is NOT here: an instrument that really does administer one
# undifferentiated pool is a design property rather than a mistake, so it abstains with
# a reason instead of raising.
expect_split_half_input_rejected <- function(method) {
  it  <- blocked_items(3L, 4L, reverse_keyed = FALSE)             # 3 scales, 12 items
  x12 <- matrix(as.double(rep_len(1:5, 120L)), nrow = 10L, ncol = 12L)
  it_noscale <- it
  it_noscale$scale <- NULL
  expect_error(score_of(method, x12, it_noscale), class = "cier_error_input")
  expect_error(score_of(method, matrix(as.double(rep_len(1:5, 50L)), 5L, 10L), it),
               class = "cier_error_input")                        # 10 cols vs 12
  expect_error(score_of(method, 1:10, it), class = "cier_error_input")
  expect_error(score_of(method, matrix(letters[1:12], nrow = 1L), it),
               class = "cier_error_input")
  invisible(NULL)
}

# A single-scale instrument abstains for everyone, with the reason naming the scale count.
expect_single_scale_abstains <- function(method) {
  it_one <- data.frame(scale = rep("A", 4L), reverse_keyed = FALSE, max = 5L)
  x <- matrix(as.double(rep_len(1:5, 40L)), nrow = 10L, ncol = 4L)
  out <- suppressWarnings(score_of(method, x, it_one))
  expect_true(all(is.na(out$value)))
  expect_match(out$reason[[1L]], "scale")
  invisible(NULL)
}
