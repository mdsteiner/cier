# Kernels for the nonparametric person-fit indices: the normed polytomous Guttman-error
# index (Gnormed) and the polytomous person-scalability index (Ht). Unlike the pure
# indirect kernels, a kernel here may raise a typed condition on a data/contract violation
# (out-of-range zero-base, fractional response). Gnormed defaults to a Monte-Carlo null
# cutoff (the exception to the value-only resolve_cutoff() path); Ht defaults to the
# percentile path but can opt in to the same Monte-Carlo null (method = "mc_null").
#
# The Monte-Carlo null GENERATOR (personfit_model_fit / personfit_model_null_matrix /
# personfit_null_scores) lives here because simulating careful respondents needs a model of
# the response data, which only these indices have; turning the resulting null into a
# cutoff is the general mc_null selector's job (R/cutoff-mc-null.R). The generator is
# shared by both indices via resolve_personfit_null_cutoff, parameterised by scoring
# kernel, tail direction, and perfect-vector rule: Ht (ht_scores, lower tail, perfect
# vectors excluded) and Gnormed (gnormed_scores, upper tail, perfect vectors allowed) draw
# from the same model-conforming generator.

# Assert that a (reverse-keyed) response matrix carries whole-number category codes. The
# kernels cast to integer before scoring, so a fractional cell (an averaged or imputed
# value) would be silently truncated into a wrong score. Raised on the full matrix (NA cells
# ignored) before any abstention short-circuit; reverse-keying and zero-basing are
# integer-exact, so this fires only on genuinely fractional input. `statistic` names the
# index in the message.
assert_integer_responses <- function(responses, statistic, call) {
  if (any(responses != round(responses), na.rm = TRUE)) {
    cier_abort(
      "cier_error_input",
      c("{.arg responses} must be whole-number category codes for {statistic}.",
        "x" = "Found a fractional response value.",
        "i" = "{statistic} scores categorical responses; recode or drop \\
               non-integer cells (it does not accept averaged or imputed \\
               fractional scores)."),
      data = list(arg = "responses"), call = call
    )
  }
  invisible(responses)
}

# Recode a (reverse-scored) complete-case block to the 0..(Ncat-1) contract by subtracting
# the per-item scale base `mins`, and check two preconditions: every cell in 0..(Ncat-1),
# and the block must attain both extremes (popularity estimates are undefined if the lowest
# or highest category never occurs). Violations are classified differently: an out-of-range
# cell is a data defect (plain cier_error_input); an unused scale extreme is otherwise-valid
# data the closed form cannot score (additionally tagged cier_error_backend_limit, so the
# screen skips-with-reason).
personfit_zero_base <- function(block, mins, ncat, call) {
  m <- sweep(block, 2L, mins)
  rng <- range(m)
  if (rng[[1L]] < 0L || rng[[2L]] > ncat - 1L) {
    cier_abort(
      "cier_error_input",
      c("After zero-basing, every response must lie in {.val 0..(Ncat - 1)}.",
        "x" = "Observed zero-based range: {.val {rng}}.",
        "i" = "Ncat = {ncat}; check {.field max} / {.field min} against \\
               the data."),
      data = list(arg = "responses", observed = rng, ncat = ncat),
      call = call
    )
  }
  if (rng[[1L]] > 0L || rng[[2L]] < ncat - 1L) {
    # An unused extreme is a property of an otherwise-valid sample the closed form cannot
    # score, so it carries the cier_error_backend_limit subclass with a data$reason, letting
    # the scoring verb record Gnormed as skipped-with-reason instead of aborting the call; a
    # direct cier_gnormed() call still gets the cier_error_input with the remedy.
    cier_abort(
      c("cier_error_backend_limit", "cier_error_input"),
      c("The responses must use the full declared scale: the lowest and highest \\
         of the {ncat} categories must each occur at least once.",
        "x" = "Observed zero-based range: {.val {rng}} (need {.val {0L}} and \\
               {.val {ncat - 1L}}).",
        "i" = "Respondents with any missing cell are dropped before scoring, so \\
               a category present only in incomplete rows does not count toward \\
               the observed span.",
        "i" = "Check {.field max} / {.field min}, or that the sample spans \\
               every category (the item-step popularities are undefined when a \\
               scale end is never used)."),
      data = list(
        arg = "responses", observed = rng, ncat = ncat,
        reason = paste0(
          "sample does not attain both scale extremes ",
          "(every end category must be observed)"
        )
      ),
      call = call
    )
  }
  storage.mode(m) <- "integer"
  m
}

# The Gnormed closed form on a complete, zero-based block `m` (rows = respondents, values
# 0..(ncat - 1); columns = items). Returns the per-respondent normed polytomous
# Guttman-error vector; the single scorer for both the cier_gnormed value and the
# Monte-Carlo null's per-replicate scoring.
#
# Construction (Molenaar 1991; Emons 2008): expand each item into its (ncat - 1) steps and
# give every item-step a popularity position (1 = most popular), ranked over all item-steps.
# For a respondent endorsing NC steps,
#   Gp   = sum(positions of endorsed steps) - NC(NC + 1)/2
# (the second term is the error-free Guttman position-sum; each excess unit is one
# inversion), normed by
#   maxG = max position-sum over allocations of NC steps - NC(NC + 1)/2,
# a max-plus knapsack over items (each contributes a 0..M-step prefix). The knapsack is
# n-independent (depends only on the popularity ordering), so it is computed once and indexed
# by each respondent's NC. Gnormed = Gp / maxG, with 0/0 -> 0 (all-min / all-max rows). `m`
# must be complete with whole-number codes in 0..(ncat - 1); the caller guarantees this.
gnormed_scores <- function(m, ncat) {
  storage.mode(m) <- "double"
  n <- nrow(m)
  p <- ncol(m)
  mm <- ncat - 1L
  # Item-step popularities P(X_j >= s), s = 1..mm, as a p x mm matrix.
  probs <- vapply(seq_len(mm), function(s) colMeans(m >= s), numeric(p))
  if (mm == 1L) probs <- matrix(probs, ncol = 1L)
  # Popularity positions (1 = most popular) over all item-steps, item-major; ties by first
  # appearance.
  pos_vect <- rank(-as.vector(t(probs)), ties.method = "first")
  posmat <- matrix(pos_vect, nrow = p, ncol = mm, byrow = TRUE)
  cs <- apply(posmat, 1L, cumsum)            # mm x p (apply transposes the result)
  if (mm == 1L) cs <- matrix(cs, nrow = 1L)
  cumrank <- cbind(0, t(cs))                 # p x (mm + 1): column k + 1 = steps 0..k
  nc <- rowSums(m)
  # Per-respondent endorsed-position sum: gather cumrank[j, m[r, j] + 1] for every (r, j) in
  # one matrix-index, then row-sum. The gather is item-major, so reshaping n x p recovers
  # contrib[r, j].
  gathered <- cumrank[cbind(rep(seq_len(p), each = n), as.vector(m) + 1L)]
  sumpos <- rowSums(matrix(gathered, nrow = n, ncol = p))
  num <- sumpos - nc * (nc + 1) / 2
  # T[k + 1] = max position-sum over allocations of k steps (max-plus knapsack, each item a
  # 0..mm-step prefix). N-independent; computed once.
  total <- p * mm
  dp <- rep(-Inf, total + 1L)
  dp[[1L]] <- 0
  for (it in seq_len(p)) {
    cr <- cumrank[it, ]
    ndp <- rep(-Inf, total + 1L)
    # Max-plus convolution of dp with this item's cumulative step positions, vectorised over
    # the step count: taking s steps shifts dp by s and adds cr[s + 1], ndp keeps the
    # elementwise max. O(p * mm) vector ops instead of the O(p * total * mm) scalar loop.
    for (s in 0:mm) {
      src <- seq_len(total + 1L - s)
      ndp[src + s] <- pmax(ndp[src + s], dp[src] + cr[[s + 1L]])
    }
    dp <- ndp
  }
  max_g <- dp - (0:total) * (1:(total + 1L)) / 2
  res <- num / max_g[nc + 1L]
  res[is.nan(res)] <- 0
  res
}

# Per-respondent Gnormed on the complete-case block, scored by gnormed_scores. `responses`
# is already reverse-keyed by the wrapper; `ncat` is the validated shared category count,
# `mins` the validated per-item base. Returns list(value, z, ncat, abstain): `value` is the
# full-length score vector (NA per missing-cell respondent, all-NA when fewer than two
# respondents complete or fewer than three items -- the recursive Guttman denominator needs
# >= 3 items); `z` is the validated zero-based complete block (NULL on wholesale abstention),
# passed to the Monte-Carlo null cutoff so it regenerates the null from the same data;
# `abstain` names the wholesale-abstention cause and count (NULL on the scoring path).
kernel_gnormed <- function(responses, ncat, mins, call) {
  n <- nrow(responses)
  value <- rep(NA_real_, n)
  # Check the whole-number contract first, so a fractional cell surfaces a typed error even
  # when the data would otherwise abstain.
  assert_integer_responses(responses, "Gnormed", call)
  if (ncol(responses) < 3L) {
    return(list(value = value, z = NULL, ncat = ncat,
                abstain = list(kind = "few_items", n = ncol(responses))))
  }
  complete <- stats::complete.cases(responses)
  if (sum(complete) < 2L) {
    return(list(value = value, z = NULL, ncat = ncat,
                abstain = list(kind = "few_complete", n = sum(complete))))
  }
  z <- personfit_zero_base(responses[complete, , drop = FALSE], mins, ncat, call)
  value[complete] <- gnormed_scores(z, ncat)
  list(value = value, z = z, ncat = ncat, abstain = NULL)
}

# ---- Shared Monte-Carlo null generator --------------------------------------
#
# A model-conforming null scored by a person-fit kernel, handed to the mc_null selector
# for the tail quantile; parameterised by scoring kernel and perfect-vector rule so it
# serves both Gnormed and Ht's opt-in null.
#
# The null must reproduce the person-to-person heterogeneity real data carries, not just its
# item marginals: two respondents with the same total differ systematically in how well their
# pattern follows the sample's item ordering, and a null that draws each item independently
# concentrates far too tightly around the centre (its tail quantile then lands mid-
# distribution and flags roughly three times the nominal rate). Drawing from a fitted latent
# structure restores that spread.

# Fit an underlying-normal graded model to the zero-based block `z`: per-item-step
# thresholds from the observed category marginals, and a latent correlation structure
# among the items. Returns list(tau, loadings, uniqueness) -- the parameters
# personfit_model_null_matrix() draws from.
personfit_model_fit <- function(z, ncat) {
  n <- nrow(z)
  p <- ncol(z)
  zi <- z
  storage.mode(zi) <- "integer"
  probs <- matrixStats::colTabulates(zi, values = seq_len(ncat) - 1L) / n
  # pmin(., 1): accumulating counts/n can land a few ulps above 1 once the remaining
  # categories are empty (measured on wide scales: excess up to 4 ulps), and qnorm() of
  # anything past 1 is NaN -- which dnorm turns into NaN means, and findInterval() then
  # rejects as an unsorted breakpoint vector with an untyped error.
  cum <- pmin(matrixStats::rowCumsums(probs), 1)
  # Thresholds on the standard-normal latent scale; +-Inf marks a category the sample
  # never used, which findInterval() then never assigns.
  tau <- stats::qnorm(cum[, -ncat, drop = FALSE])
  edges <- cbind(-Inf, tau, Inf)
  dens <- stats::dnorm(edges)                        # 0 at both infinite ends
  # E[latent | category], the optimal recode of the observed codes. An unused category
  # divides by zero, and both non-finite outcomes are real: 0/0 -> NaN in the interior,
  # and (tiny)/0 -> Inf on an empty TOP category, whose left edge is a finite-but-huge
  # threshold while its right edge is the literal Inf. The fill must stay `!is.finite`:
  # an Inf left in place reaches `probs * means^2` as 0 * Inf = NaN, which propagates
  # into kappa and turns `kappa > 0` into NA. Unused categories are never drawn, so 0 is
  # the right value for both.
  means <- (dens[, -(ncat + 1L), drop = FALSE] - dens[, -1L, drop = FALSE]) / probs
  means[!is.finite(means)] <- 0
  # kappa_j = SD of the recode = corr(recode, latent): how much of the latent variance
  # survives categorisation.
  kappa <- sqrt(rowSums(probs * means^2))
  w <- matrix(means[cbind(rep(seq_len(p), each = n), as.vector(zi) + 1L)],
              nrow = n, ncol = p)
  c(list(tau = tau),
    personfit_factor_structure(personfit_latent_cor(w, kappa), n))
}

# Latent correlation among the items from their recodes `w`: cor(w_j, w_k) equals
# kappa_j kappa_k rho_jk to first order, so dividing out the kappas de-attenuates the
# categorisation. Constant items (kappa = 0) carry no information and are left
# uncorrelated. Clipped off +-1 so the eigen step stays well conditioned.
personfit_latent_cor <- function(w, kappa) {
  p <- length(kappa)
  r <- diag(p)
  ok <- kappa > 0
  if (sum(ok) > 1L) {
    rr <- stats::cor(w[, ok, drop = FALSE]) / outer(kappa[ok], kappa[ok])
    rr[] <- pmax(pmin(rr, 0.99), -0.99)
    diag(rr) <- 1
    r[ok, ok] <- rr
  }
  r
}

# Reduce the latent correlation to a factor structure: keep the eigenvalues above the
# Marchenko-Pastur edge for a structureless p x p correlation estimated from n rows, so
# sampling noise is not resimulated as signal, and give each item the residual variance
# that returns it to unit scale. With no eigenvalue above the edge the null has no
# common structure and the items are drawn independently.
personfit_factor_structure <- function(r, n) {
  p <- ncol(r)
  e <- eigen(r, symmetric = TRUE)
  k <- sum(e$values > (1 + sqrt(p / n))^2)
  loadings <- if (k == 0L) {
    matrix(0, nrow = p, ncol = 0L)
  } else {
    e$vectors[, seq_len(k), drop = FALSE] *
      rep(sqrt(e$values[seq_len(k)]), each = p)
  }
  h <- rowSums(loadings^2)
  # Principal-component loadings absorb some unique variance, so an item's communality
  # can reach 1; rescale those rows to leave a residual.
  over <- h > 0.99
  if (any(over)) {
    loadings[over, ] <- loadings[over, , drop = FALSE] * sqrt(0.99 / h[over])
    h[over] <- 0.99
  }
  # An eigenvector is fixed only up to sign, and LAPACK's choice can flip when the input
  # changes in its last bits -- which reordering the rows alone does, since cor() sums over
  # them. A flipped column draws the same distribution but reverses the REALISED draw at a
  # fixed seed, so the null, and every cutoff read off it, would move with the row order.
  # Pin each column to a positive largest-magnitude element (ties by lowest index). Last,
  # after the row rescale above: that rescale is sign-preserving, so it cannot undo the
  # choice, but it can move which element is the largest -- and pinning the value actually
  # returned is what makes the sign a property callers can check.
  if (k > 0L) {
    lead <- apply(abs(loadings), 2L, which.max)
    flip <- loadings[cbind(lead, seq_len(k))] < 0
    loadings[, flip] <- -loadings[, flip, drop = FALSE]
  }
  list(loadings = loadings, uniqueness = sqrt(1 - h))
}

# Draw an `nreps` x p model-conforming null from a personfit_model_fit() fit: a latent
# normal vector per simulated respondent (common factors plus item-specific residual),
# categorised at the fitted thresholds.
personfit_model_null_matrix <- function(fit, nreps) {
  p <- nrow(fit$tau)
  k <- ncol(fit$loadings)
  y <- matrix(stats::rnorm(nreps * p), nrow = nreps) *
    rep(fit$uniqueness, each = nreps)
  if (k > 0L) {
    y <- y + matrix(stats::rnorm(nreps * k), nrow = nreps) %*% t(fit$loadings)
  }
  out <- matrix(0L, nrow = nreps, ncol = p)
  for (j in seq_len(p)) {
    out[, j] <- findInterval(y[, j], fit$tau[j, ])
  }
  out
}

# Draw a model-conforming null and score it with the index's own closed form. `score` is
# that kernel applied to the null matrix (a closure over any extra args -- e.g. ncat for
# Gnormed); `perfect` is "allowed" (Gnormed scores perfect vectors) or "excluded" (drop
# constant rows, as Ht needs), a perfect vector being a constant row (zero variance) tested
# via matrixStats::rowVars > 0. The RNG is the caller's responsibility.
#
# Returns the null score vector, or NULL when the null degenerated past scoring. Both
# degenerate cases are properties of the SAMPLE the null was fitted to rather than of the
# cutoff rule, so they are signalled here for the index to name in its own vocabulary
# (warn_ht_abstention) instead of reaching the selector's generic `no_null`.
personfit_null_scores <- function(z, ncat, score, perfect = "allowed", nreps = 1000L) {
  null <- personfit_model_null_matrix(personfit_model_fit(z, ncat), nreps)
  if (identical(perfect, "excluded")) {
    null <- null[matrixStats::rowVars(null) > 0, , drop = FALSE]
  }
  # A whole-sample statistic cannot be scored on fewer than two null vectors (an empty matrix
  # errors, a single row's column totals collapse to NaN). Perfect-vector exclusion (Ht) is
  # what normally gets it there -- a sample whose items are each pinned to one category fits
  # a null that can only draw that category -- but the guard stays outside that branch so a
  # null too small to score is never scored, whatever made it small.
  if (nrow(null) < 2L) {
    return(NULL)
  }
  pfs <- score(null)
  # Backstop: the null is big enough to score but every vector scores NA, leaving nothing
  # to resample.
  if (!any(is.finite(pfs))) {
    return(NULL)
  }
  pfs
}

# The reference distribution the `mc_null` selector cuts against, as a scoring-side
# DIAGNOSTIC rather than a cutoff. `NULL` when the caller asked for none, or when the index
# abstained wholesale and there is no scored block to fit a null to.
#
# WHY THE NULL TRAVELS ON THE SCORE RECORD AND THE CUTOFF DOES NOT. `mc_null` is the one
# selector whose input is neither the scores nor anything the user holds: it is a sample of
# the same index scored on simulated careful respondents, and only the owning index can
# simulate it -- it needs the scored block, the category counts, and the perfect-vector rule,
# none of which a score record carries and the last of which differs between the two
# person-fit indices. Handing the cutting verb the response block instead would make it
# re-derive the keyed matrix each index scores, and a null fitted to a block that is not
# exactly the block that was scored is a wrong cutoff that looks right. So the index emits
# the null where it already has all three, and the selector takes the tail quantile. The
# record still carries no cutoff: a reference distribution is data, and the same one answers
# at any `alpha` the caller later names, without re-simulating.
#
# IT IS OPT-IN because scoring must not pay for a cutting decision. Generating it is one
# model fit plus one scoring pass over `null_reps` simulated rows -- measured at 17-37 ms,
# which is 0.2x to 1.6x the cost of scoring the sample itself, so a battery looping over
# arms would double its person-fit time for a cutoff it may never resolve.
personfit_null_diagnostic <- function(res, null_reps, seed, perfect, score) {
  if (null_reps < 1L || is.null(res$z)) {
    return(NULL)
  }
  with_local_seed(seed, function() {
    personfit_null_scores(res$z, res$ncat, score = score, perfect = perfect,
                          nreps = null_reps)
  })
}

# Compose the null generator and the general mc_null selector into one cutoff value.
# `tail` is the flag direction and `level` the selector's nominal. Returns NA_real_ (a
# clean abstention, which the caller names) when the null is too degenerate to score.
personfit_null_cutoff <- function(z, ncat, score, tail = "upper",
                                  perfect = "allowed", level = 0.05,
                                  nreps = 1000L, breps = 1000L,
                                  call = rlang::caller_env()) {
  pfs <- personfit_null_scores(z, ncat, score, perfect, nreps)
  if (is.null(pfs)) {
    return(NA_real_)
  }
  # THE RENAME STOPS HERE. Read off a simulated null the number IS a calibrated nominal, so
  # the selector takes it as `alpha`; this chain keeps the neutral `level` because it also
  # carries Ht's `share`, and carrying `alpha` any further up would put a calibrated-level
  # name on a review budget -- the one conflation the package refuses.
  resolve_mc_null_cutoff(pfs, direction = tail, alpha = level, breps = breps,
                         call = call)$cutoff
}

# Resolve a person-fit Monte-Carlo null cutoff: fit the model-conforming null to the scored
# block `z`, score its draws with the same closed form the index uses, and take the `tail`
# bootstrap quantile at `level`. `score`/`tail`/`perfect` are the only per-index choices
# (Gnormed: gnormed_scores / "upper" / "allowed"; Ht: ht_scores / "lower" / "excluded",
# constant vectors being unscalable). A non-NULL `seed` is applied locally via
# with_local_seed() (the caller's global .Random.seed is restored on exit); a NULL seed draws
# from the ambient stream. The seed covers the generator AND the selector's bootstrap --
# both draw, so seeding only the simulation would leave the cutoff varying run to run.
resolve_personfit_null_cutoff <- function(z, ncat, level, seed, score, tail, perfect,
                                          call = rlang::caller_env()) {
  with_local_seed(seed, function() {
    personfit_null_cutoff(z, ncat, score = score, tail = tail,
                          perfect = perfect, level = level, call = call)
  })
}

# Emit the typed wholesale-abstention warning naming why Gnormed could not be scored: too few
# items (Guttman denominator needs >= 3) or too few complete respondents (>= 2). The class
# stays cier_warning_insufficient_items, the shared abstention class.
warn_gnormed_abstention <- function(abstain, call) {
  n <- abstain$n
  if (identical(abstain$kind, "few_items")) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve a Gnormed cutoff: only {n} item{?s} present.",
        "i" = "The recursive Guttman denominator needs at least three items; \\
               returning {.val NA} as the cutoff."),
      data = list(reason = "fewer than three items", status = "too_few_items",
                  n_items = n), call = call
    )
  } else {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve a Gnormed cutoff: only {n} complete respondent{?s}.",
        "i" = "Gnormed needs at least two complete respondents; returning \\
               {.val NA} as the cutoff."),
      data = list(reason = "fewer than two complete respondents",
                  status = "too_few_complete", n_used = n, n_required = 2L),
      call = call
    )
  }
}

# Resolve the flagging cutoff for cier_gnormed from the kernel result `res`: a literal
# `cutoff` passes through verbatim (already validated by the wrapper); otherwise the
# Monte-Carlo null at nominal `alpha` (NULL `alpha` uses the package default). On wholesale
# abstention (no scored block) there is no null to build, so the cutoff is NA -- flagging no
# one -- and the warning names the cause `res$abstain` carries.
resolve_gnormed_cutoff <- function(res, alpha, cutoff, default_alpha, seed,
                                   call = rlang::caller_env()) {
  if (!is.null(cutoff)) {
    return(cutoff)
  }
  if (is.null(res$z)) {
    warn_gnormed_abstention(res$abstain, call)
    return(NA_real_)
  }
  # Gnormed flags high misfit (upper tail), perfect-ALLOWED (straightliners score).
  resolve_personfit_null_cutoff(
    res$z, res$ncat, if (is.null(alpha)) default_alpha else alpha, seed,
    score = function(null) gnormed_scores(null, res$ncat),
    tail = "upper", perfect = "allowed", call = call
  )
}

# Sort each respondent's responses ascending and return an unnamed double matrix. This
# per-row sort is ~97% of kernel_ht's cost: for small-integer rating-scale codes a counting
# sort avoids the comparison-sort log factor and is ~20x faster than t(apply(., sort)).
#
# PRECONDITION (caller upholds; not re-checked on the hot path): z holds whole numbers in
# 0..m, `m` IS max(z), and z has >= 2 columns. kernel_ht guarantees all three and passes the
# max it already computed.
#
# Scales wider than `max_cats` fall back to the comparison sort. The bound is on memory, not
# speed: the counting sort's cum / index structures are O(n * m), so the fallback caps that
# allocation against pathological input. 100 clears every real rating scale (incl. 0..100).
personfit_sorted_rows <- function(z, m = max(z), max_cats = 100L) {
  if (m > max_cats) {
    sorted <- t(apply(z, 1L, sort))
    dimnames(sorted) <- NULL
    storage.mode(sorted) <- "double"
    return(sorted)
  }
  n <- nrow(z)
  p <- ncol(z)
  # Difference-array counting sort, O(n * p + n * m): per-row category counts give
  # cum[, k] = #(values < k), so value k's run starts at sorted-column cum[, k] + 1 (skip
  # rows where k is absent). Scatter a +1 at each run start, then a row cumsum turns the step
  # markers back into the ascending sorted values.
  zi <- z
  storage.mode(zi) <- "integer"
  cum <- matrixStats::rowCumsums(matrixStats::rowTabulates(zi, values = 0:m))
  starts <- cum[, seq_len(m), drop = FALSE] + 1L
  w <- which(starts <= p)
  lin <- (starts[w] - 1L) * n + (w - 1L) %% n + 1L
  sorted <- matrixStats::rowCumsums(matrix(tabulate(lin, n * p), n, p))
  storage.mode(sorted) <- "double"
  sorted
}

# The Ht closed form on a complete, zero-based block `z` (rows = respondents, codes 0..m;
# columns = items). Returns the per-respondent person-scalability vector -- the Frechet /
# rearrangement collapse of the transposed Mokken scalability; the single scorer for both the
# cier_ht value and the Monte-Carlo null's per-replicate scoring. For each respondent v,
#   Ht_v = cov_p(z_v, Tot - z_v) / cov_p(sort z_v, SortedTot - sort z_v),
# where cov_p is the population covariance across the p items, Tot = colSums(z), and
# SortedTot = colSums of the per-row-sorted block (the comonotonic maximum: sort both, pair).
# This is the bilinearity collapse of sum_{w != v} cov(z_v, z_w) over the off-diagonal, so
# the cost is linear in n (one O(n * p) covariance pass plus the per-respondent counting sort)
# and never materialises the n x n person matrix, with no category ceiling. `m` IS max(z). A
# non-finite ratio -> NA (the denominator collapses to 0 on a zero-variance / straightline
# row); `z` must be complete with whole-number codes 0..m, which the caller guarantees.
ht_scores <- function(z, m = max(z)) {
  p <- ncol(z)
  # The one R-level pass (~97% of the cost): per-row ascending sort (counting sort,
  # comparison-sort fallback for pathologically wide scales).
  sorted <- personfit_sorted_rows(z, m)
  tot <- colSums(z)
  sorted_tot <- colSums(sorted)
  # Per-respondent population covariance across the p items, cov_p(x, T - x), T the per-item
  # column total. Expanded so the only cross term is a matrix-vector product -- no n x p total
  # matrix is materialised:
  #   cov_p(x, T - x) = (x %*% T)/p - E_j[x^2] - E_j[x] * (mean(T) - E_j[x]).
  # `x^2` (not x * x) so an integer x squares in double -- no integer-overflow path.
  pcov_tot <- function(x, col_tot) {
    mx <- rowMeans(x)
    as.numeric(x %*% col_tot) / p - rowMeans(x^2) - mx * (sum(col_tot) / p - mx)
  }
  v <- pcov_tot(z, tot) / pcov_tot(sorted, sorted_tot)
  v[!is.finite(v)] <- NA_real_
  # The Frechet bound holds the ratio inside [-1, 1]; the expanded covariance above cancels,
  # so the clamp is what keeps the arithmetic inside the bound as well as the algebra.
  clamp_correlation(v)
}

# Per-respondent polytomous person-scalability Ht on the complete-case block, scored by
# ht_scores. `responses` is already reverse-keyed by the wrapper. Returns list(value, cause,
# z, ncat, abstain): `value` is the full-length score vector (NA per missing-cell respondent;
# NA per complete straightliner, a zero-variance row being structurally unscalable; all NA on
# wholesale abstention -- fewer than two items, complete respondents, or varying respondents),
# and `cause` the per-respondent abstention code beside it (1 an unanswered item, 2 no
# variance), NULL where the abstention was wholesale and one sentence covers the column.
# `z` is the validated globally zero-based complete block (codes 0..m, NULL on wholesale
# abstention) and `ncat` = m + 1, both handed to the opt-in Monte-Carlo null cutoff;
# `abstain` names the wholesale-abstention cause and count. Ht is a covariance ratio bounded
# in [-1, 1] (the Frechet bound). A fractional cell raises first via assert_integer_responses().
kernel_ht <- function(responses, call = rlang::caller_env()) {
  n <- nrow(responses)
  value <- rep(NA_real_, n)
  assert_integer_responses(responses, "Ht", call)
  wholesale <- function(kind, count) {
    list(value = value, cause = NULL, z = NULL, ncat = NA_integer_,
         abstain = list(kind = kind, n = count))
  }
  # Person scalability needs >= 2 items: with a single column the per-row variance below is
  # NA, turning the guard into `if (NA)` (an untyped error) rather than a clean abstention.
  if (ncol(responses) < 2L) {
    return(wholesale("few_items", ncol(responses)))
  }
  complete <- stats::complete.cases(responses)
  if (sum(complete) < 2L) {
    return(wholesale("few_complete", sum(complete)))
  }
  z <- responses[complete, , drop = FALSE]
  # rowVars (Bessel n - 1, like stats::var) in one C-vectorised pass instead of a per-row
  # var() dispatch; a row is constant iff its variance is 0.
  row_var <- matrixStats::rowVars(z)
  if (sum(row_var > 0) < 2L) {
    return(wholesale("few_varying", sum(row_var > 0)))
  }
  # Global zero-base to codes 0..m. The covariance ratio is translation-invariant, so this
  # does not change the score; it keeps the closed form on small integers, so the
  # min-invariance contract (1..K and 0..(K-1) score identically) holds exactly. z may stay
  # integer: the covariance squares use `^2`, always double.
  z_min <- min(z)
  m <- max(z) - z_min
  z <- z - z_min
  v <- ht_scores(z, m)
  # A straightliner has den == 0 in exact arithmetic but can be floating-point noise, so key
  # its abstention off the row variance; ht_scores already mapped any other non-finite ratio
  # to NA.
  v[row_var == 0] <- NA_real_
  value[complete] <- v
  # An incomplete row never reached the block, so its cause is the unanswered item rather
  # than a variance nobody measured.
  cause <- rep(1L, n)
  cause[complete] <- ifelse(is.na(v), 2L, 0L)
  # A single global ncat = m + 1 is correct even for heterogeneous category counts (an item
  # never reaching the global max has zero frequency at those levels).
  list(value = value, cause = cause, z = z, ncat = m + 1L, abstain = NULL)
}

# Emit the typed warning naming why the Ht Monte-Carlo null could not be resolved: too few
# items (< 2), complete respondents (< 2), non-constant complete respondents (< 2), or a
# "degenerate_null" (a straightliner-dominated sample whose resample leaves < 2 non-constant
# null vectors after perfect-vector exclusion). The class stays
# cier_warning_insufficient_items, the shared abstention class, so callers treat them alike.
warn_ht_abstention <- function(abstain, call) {
  if (identical(abstain$kind, "degenerate_null")) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve an Ht Monte-Carlo null cutoff: the simulated null \\
         degenerated to fewer than two non-constant response vectors.",
        "i" = "This arises when the scored sample pins each item to a single \\
               category -- the fitted null then draws only constant vectors, \\
               which Ht excludes; returning {.val NA} as the cutoff."),
      data = list(reason = "degenerate Monte-Carlo null",
                  status = "degenerate_null"), call = call
    )
    return(invisible(NULL))
  }
  n <- abstain$n
  if (identical(abstain$kind, "few_items")) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve an Ht Monte-Carlo null cutoff: only {n} item{?s} present.",
        "i" = "Person scalability needs at least two items; returning {.val NA} \\
               as the cutoff."),
      data = list(reason = "fewer than two items", status = "too_few_items",
                  n_items = n), call = call
    )
  } else if (identical(abstain$kind, "few_complete")) {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve an Ht Monte-Carlo null cutoff: only {n} complete \\
         respondent{?s}.",
        "i" = "Ht needs at least two complete respondents; returning {.val NA} \\
               as the cutoff."),
      data = list(reason = "fewer than two complete respondents",
                  status = "too_few_complete", n_used = n, n_required = 2L),
      call = call
    )
  } else {
    cier_warn(
      "cier_warning_insufficient_items",
      c("Cannot resolve an Ht Monte-Carlo null cutoff: only {n} complete \\
         respondent{?s} with response variance.",
        "i" = "Ht needs at least two non-constant complete respondents; returning \\
               {.val NA} as the cutoff."),
      data = list(reason = "fewer than two non-constant complete respondents",
                  status = "too_few_varying", n_used = n, n_required = 2L),
      call = call
    )
  }
}

# Resolve the opt-in Ht Monte-Carlo null cutoff from the kernel result `res`. On wholesale
# abstention (no scored block) the cutoff is NA -- flagging no one -- and the warning names
# the cause `res$abstain` carries; otherwise build the null from the scored block at
# `level` (the wrapper's `share`). The literal-`cutoff` override is handled in the wrapper.
# A scored block can still yield no cutoff when the null degenerates; surface that as the
# same typed abstention.
resolve_ht_cutoff <- function(res, level, seed, call = rlang::caller_env()) {
  if (is.null(res$z)) {
    warn_ht_abstention(res$abstain, call)
    return(NA_real_)
  }
  # Ht flags low scalability (lower tail), perfect-excluded (constant vectors are
  # unscalable).
  cutoff <- resolve_personfit_null_cutoff(
    res$z, res$ncat, level, seed,
    score = ht_scores, tail = "lower", perfect = "excluded", call = call
  )
  if (is.na(cutoff)) {
    warn_ht_abstention(list(kind = "degenerate_null"), call)
  }
  cutoff
}
