# Local-seed RNG helpers (with_local_seed): a non-NULL seed leaves the global
# `.Random.seed` byte-identical to its pre-call state; a NULL seed is a transparent
# pass-through drawing from the ambient stream.

# Restore the captured pre-set.seed() state: re-assign saved `.Random.seed`, or remove
# it when none existed.
restore_random_seed <- function(saved) {
  global <- globalenv()
  if (is.null(saved)) {
    if (exists(".Random.seed", envir = global, inherits = FALSE)) {
      rm(".Random.seed", envir = global)
    }
  } else {
    global[[".Random.seed"]] <- saved
  }
}

# Run thunk `fn` under a temporary local seed and return its value. Non-NULL `seed`
# saves, set.seed()s, and restores on exit; NULL `seed` is a pass-through.
with_local_seed <- function(seed, fn) {
  if (!is.null(seed)) {
    saved <- globalenv()[[".Random.seed"]]   # NULL when no RNG has been drawn yet
    on.exit(restore_random_seed(saved), add = TRUE)
    set.seed(seed)
  }
  fn()
}

# ---- Per-index substreams ---------------------------------------------------
#
# One seed covering a battery must not put its members on ONE sequential stream: they would
# draw in run order, so dropping an index moves every later member's draws and with them its
# cutoff -- two runs of the same package version, differing only in which indices were asked
# for, would disagree. Each member instead gets a substream derived from (seed, method id)
# alone: independent of run order, of which other members ran, and of how many draws anything
# else made.

# Exact 32-bit multiply in doubles. A 16-bit split keeps every partial product below 2^48,
# where a double is still an exact integer; a plain a * b would lose bits past 2^53. Both
# helpers reduce mod 2^32 on the way in, so they are total: a negative or oversized operand
# wraps like any other 32-bit word instead of silently returning a value outside [0, 2^32).
mul32 <- function(a, b) {
  a <- a %% 4294967296
  b <- b %% 4294967296
  ((a %/% 65536 * b) %% 65536 * 65536 + a %% 65536 * b) %% 4294967296
}

# Exact 32-bit xor. bitwXor() coerces to integer and returns NA for anything at or above
# 2^31, so the halves are xored separately and reassembled.
xor32 <- function(a, b) {
  a <- a %% 4294967296
  b <- b %% 4294967296
  bitwXor(a %/% 65536, b %/% 65536) * 65536 + bitwXor(a %% 65536, b %% 65536)
}

# The substream seed for `key` off the base `seed`: FNV-1a over the key's bytes, mixed with
# the seed, avalanched, and folded into the 1..(2^31 - 1) range set.seed() accepts. Pure and
# portable -- it draws no random numbers and depends on nothing but its two arguments, so the
# same (seed, key) gives the same substream in any call order on any platform.
derive_stream_seed <- function(seed, key) {
  h <- 2166136261                              # FNV-1a offset basis
  for (b in as.integer(charToRaw(key))) {
    h <- mul32(xor32(h, b), 16777619)          # FNV-1a prime
  }
  x <- mul32(xor32(h, as.double(seed) %% 4294967296), 2654435761)
  x <- mul32(xor32(x, x %/% 65536), 2246822519)
  x <- xor32(x, x %/% 8192)
  1 + x %% 2147483647
}

# Give each of `methods` its own substream off `seed`, spliced into that index's `control`
# entry. An explicit per-index `seed` wins, and an index with no `seed` argument is left
# alone. A NULL `seed` splices nothing: there is no reproducible run to protect.
splice_stream_seeds <- function(control, methods, seed) {
  if (is.null(seed)) {
    return(control)
  }
  for (m in methods) {
    if (!is.null(control[[m]]$seed) ||
          !"seed" %in% names(formals(match.fun(m)))) {
      next
    }
    control[[m]] <- c(control[[m]], list(seed = derive_stream_seed(seed, m)))
  }
  control
}
