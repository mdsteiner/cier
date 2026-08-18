# The attainable range of a score, and the abstention a cutoff outside it makes.
#
# ---- the failure this exists for ---------------------------------------------
#
# A cutoff can land where the statistic cannot go, and when it does the rule flags nobody
# while reporting a healthy status. That is not an abstention: the flags are FALSE rather
# than NA, so the abstention doctrine does not catch it, and a reader takes the zero as
# evidence that this sample holds nobody unusual. It is not evidence of anything -- the
# rule could not have flagged anybody whatever the respondents did.
#
# It is NOT confined to a published threshold longer than the questionnaire. A DATA-DRIVEN
# fence lands there too: the adjusted boxplot's medcouple saturates at +1 on a tie-heavy
# right-skewed score, exp(3 mc) then throws the upper whisker far past q3, and on a
# lattice-valued index the fence resolves above the arithmetic maximum. Since a cutoff
# record resolves EVERY admissible rule by default, that fence runs on every such score
# unless something stops it. So the range is registered here and every resolved cutoff is
# checked against it, whichever selector produced it.
#
# ---- the grain is (index, scoring unit, design), not the index ---------------
#
# The bound is a property of the index AND the block of items it was taken over AND the
# sample: max LongString's is the scored item count of the SCORING UNIT, IRV's is fixed by
# the response lattice and by how many items the respondent answered, and classical
# Mahalanobis's is (n - 1)^2 / n. Since `by = "scale"` a scale cell and a survey cell have
# different bounds for the same index, and a survey-level bound inherited by a scale cell is
# wrong in the direction that abstains on thresholds respondents do reach. So the range is
# computed on the unit's own routed inputs, in the dispatcher, and travels on that column's
# diagnostics.
#
# WHERE RESPONDENTS DIFFER IT IS THE MAXIMUM OVER RESPONDENTS, NEVER A MEAN. A threshold is
# unattainable only if NO respondent could have reached it, so a mean would abstain on
# thresholds some respondents do reach.
#
# ---- an index earns a row here only when its bound is exact -------------------
#
# Three do. A loose bound is worse than none: it converts "this rule flagged nobody" into
# "this rule was not asked", which is the same substitution in the other direction. An
# index with no row is simply not checked.

# Per index, the attainable range on one scoring unit's routed inputs: `min`, `max`, and
# `basis`, the sentence that says what fixed them. `d` is what the scorer is handed, so
# `$responses` is already the matrix this index reads and `$k` the SCORED column count.
# Held by NAME and resolved on use, as the scorer table is: a list of the functions
# themselves is evaluated where it is written and so depends on where in the file they are
# defined.
.cier_attainable_ranges <- c(cier_longstring = "attainable_longstring",
                             cier_irv        = "attainable_irv",
                             cier_mahalanobis = "attainable_mahalanobis")

# One index's range on one scoring unit, or NULL where none is registered.
attainable_range <- function(method, d) {
  at <- match(method, names(.cier_attainable_ranges))
  if (is.na(at)) NULL else match.fun(.cier_attainable_ranges[[at]])(d)
}

# Max LongString. A run breaks at a missing cell (kernel_longstring restarts there), so the
# longest run any respondent could possibly show is the longest contiguous stretch of
# ANSWERED cells in the sequence they were shown, maximised over respondents.
#
# THE BOUND IS J ON A GAPLESS SEQUENCE, which is what a caller hands in when every
# administered slot belongs to a scored item. A caller who leaves slots unclaimed -- check
# items dropped from the panel, say -- gets a tighter bound, and `basis` tells them so,
# because a run nobody could have experienced is not a run. The gapless count is reported
# beside the realised one rather than substituted for it: computing the tighter bound and
# reporting the looser one would abstain on thresholds no respondent could reach.
attainable_longstring <- function(d) {
  observed <- longest_run_available(d$responses)
  # Nobody answered anything, so nobody has a score and there is nothing to bound. The
  # selector's own `too_few_scores` abstention is the more specific advice there.
  if (observed == 0L) {
    return(NULL)
  }
  list(min = 1, max = as.numeric(observed),
       basis = if (observed >= d$k) {
         sprintf("a run cannot exceed the %d scored item%s", d$k,
                 if (d$k == 1L) "" else "s")
       } else {
         sprintf(paste("the longest unbroken stretch of answered items any respondent was",
                       "shown is %d, of %d scored"), observed, d$k)
       })
}

# The longest unbroken stretch of answered items any respondent was shown. On a complete
# block that is the whole block, so the sweep below -- which costs a handful of n-length
# temporaries per column, on a matrix that runs to millions of cells -- is skipped for the
# common case rather than run to rediscover it.
longest_run_available <- function(responses) {
  if (nrow(responses) == 0L || ncol(responses) == 0L) {
    return(0L)
  }
  if (!anyNA(responses)) {
    return(ncol(responses))
  }
  max(longest_present_run(responses))
}

# The longest contiguous run of non-missing cells per row. Same column sweep
# kernel_longstring uses, over presence rather than equality, so the two cannot disagree
# about where a run breaks.
longest_present_run <- function(responses) {
  if (ncol(responses) == 0L) {
    return(integer(0L))
  }
  current <- as.integer(!is.na(responses[, 1L]))
  best <- current
  for (j in seq_len(ncol(responses))[-1L]) {
    current <- (current + 1L) * !is.na(responses[, j])
    best <- pmax(best, current)
  }
  best
}

# IRV. The sample SD of J values each confined to the response lattice is largest when the
# row splits as evenly as possible between the two ends of that lattice: with m of J values
# at one end, sum((x - xbar)^2) = m (J - m) span^2 / J, so the maximum SD is
# span sqrt(m (J - m) / (J (J - 1))) at m = floor(J / 2).
#
# That is DECREASING in J, so the maximum over respondents sits at the SHORTEST answered
# row rather than the longest -- one more reason it cannot be a mean. `span` is the widest
# gap the lattice allows anywhere in the block, which is exact on a battery of one width and
# an upper bound on a mixed one; a bound that errs wide is the right direction here, since
# the abstention must fire only where the cut is certainly out of reach.
attainable_irv <- function(d) {
  span <- lattice_span(d)
  # rowCounts() rather than rowSums(!is.na()): the second materialises a logical copy of
  # the whole matrix, which is 63 MB at the largest corpus shape for a per-row count.
  answered <- ncol(d$responses) - matrixStats::rowCounts(d$responses, value = NA_real_)
  answered <- answered[answered >= 2L]
  if (is.na(span) || length(answered) == 0L) {
    return(NULL)
  }
  j <- min(answered)
  m <- j %/% 2L
  list(min = 0, max = span * sqrt(m * (j - m) / (j * (j - 1))),
       basis = sprintf(paste("a %s-wide response range split evenly across the %d items",
                             "the shortest scored row answered"), format(span), j))
}

# The widest response span the block allows: the declared lattice where `items` carries
# `max` (and `min`, defaulting to 1 as everywhere else), and always at least the span the
# responses actually show. NA where neither is readable, which withdraws the range rather
# than guessing one.
#
# A DECLARED LATTICE MAY NEVER NARROW THE SPAN BELOW THE OBSERVED ONE. `min` defaults to 1,
# so a zero-based or negative coding that declares only `max` would otherwise register a
# ceiling beneath scores the sample produced, and every upper-tail rule on that column would
# abstain saying no respondent could reach a cut dozens of them exceeded. Taking the wider
# of the two costs nothing where the declaration is right and is the only safe direction
# where it is not.
lattice_span <- function(d) {
  observed <- observed_span(d$responses)
  maxs <- d$items[["max"]]
  if (is.null(maxs) || length(maxs) != ncol(d$responses) || !is_finite_whole(maxs)) {
    return(observed)
  }
  mins <- d$items[["min"]]
  # Length-checked exactly as `max` is: a `min` column that does not line up with these
  # items describes a different block, and taking its minimum would move the ceiling.
  if (is.null(mins) || length(mins) != ncol(d$responses) || !is_finite_whole(mins)) {
    mins <- rep(1L, ncol(d$responses))
  }
  max(c(max(maxs) - min(mins), observed), na.rm = TRUE)
}

# The span the responses themselves show. colRanges() rather than a mask over every cell:
# the mask is a full-size copy for two scalars, and the per-column summary is 2J numbers.
observed_span <- function(responses) {
  if (length(responses) == 0L) {
    return(NA_real_)
  }
  ends <- matrixStats::colRanges(responses, na.rm = TRUE)
  ends <- ends[is.finite(ends)]
  if (length(ends) == 0L) NA_real_ else max(ends) - min(ends)
}

# Classical Mahalanobis. D^2 <= (n - 1)^2 / n whatever the data, because the centroid it is
# measured from includes the respondent being measured. One arithmetic, shared with
# mahalanobis_range(), which reports the same ceiling beside the score.
#
# EXACT ONLY ON COMPLETE DATA, so an incomplete block registers no range at all. The kernel
# estimates the covariance PAIRWISE and zero-fills the centred missing cells, and that
# estimator is not the one the identity is derived for: on a block with missingness the
# observed distances run past the closed form, so registering it would withdraw cuts sitting
# inside the scores the same record reports. This module's rule is that an index earns a row
# only when its bound is exact, and here that means only when the block is complete.
attainable_mahalanobis <- function(d) {
  if (anyNA(d$responses)) {
    return(NULL)
  }
  n <- nrow(d$responses)
  list(min = 0, max = mahalanobis_max(n),
       basis = sprintf(paste("D^2 <= (n - 1)^2 / n at n = %d, since the centroid includes",
                             "the respondent measured from it"), n))
}

mahalanobis_max <- function(n) {
  (n - 1)^2 / n
}

# Why a method that registers a bound produced none here, or NULL where saying so would be
# noise. One sentence per registered index, because each declines for its own reason and
# "unavailable" would say nothing actionable.
#
# ONLY MAHALANOBIS EARNS A SENTENCE, and the others earn silence for a reason rather than by
# omission. LongString and IRV withhold their bound exactly when NOBODY WAS SCORED -- no run
# was observed, or no row answered two items -- and the evaluated-nobody veto already
# withdraws every cut on such a column with a more specific reason. Reporting a missing
# range there would add a second line about the same empty column, and this line only works
# if it stays rare enough to read. Mahalanobis is the case where the column IS scored and
# the check silently stops running.
attainable_withheld_reason <- function(method) {
  switch(
    method,
    cier_mahalanobis = paste("the block has missing responses, so the covariance is",
                             "estimated pairwise and the closed-form ceiling does not hold"),
    NULL
  )
}

# ---- the veto ----------------------------------------------------------------

# Whether the cutoff lies inside the range the statistic can reach. Strictly a question
# about the THRESHOLD, and deliberately not about the comparator: a cut sitting exactly on
# the attainable maximum is a cut respondents reach, and whether the strict comparator then
# flags them is a decision the record already reports as `n_flagged` beside `n_tied`.
# Folding the comparator in here withdrew cuts the sample demonstrably attained -- and
# `conformal`, whose comparator is forced strict, lands its order statistic on the ceiling
# routinely on a bounded index.
#
# A NON-FINITE cutoff passes untouched. NA is an abstention some other rule already made,
# and +/-Inf is conformal's `alpha_unattainable`: a cut everybody was evaluated against that
# flags nobody, which is a decision rather than a failure to reach one, and turning it into
# an abstention would erase the one non-abstaining "flags nobody" outcome the package has.
cutoff_is_attainable <- function(cutoff, range, direction) {
  if (is.null(range) || !is.finite(cutoff)) {
    return(TRUE)
  }
  if (identical(direction, "upper")) cutoff <= range$max else cutoff >= range$min
}

# How far past the boundary the cut landed, as a multiple of the attainable maximum. Only
# defined on an upper cut against a positive ceiling; NA otherwise, where the honest report
# is the two numbers rather than their ratio.
attainable_multiple <- function(cutoff, range, direction) {
  if (!identical(direction, "upper") || is.null(range) || range$max <= 0) {
    return(NA_real_)
  }
  cutoff / range$max
}

# Why a cut outside the range withdrew, in the shape warn_selector_abstention() takes. The
# realised multiplier goes in the reason where it exists, because that number is the whole
# finding: a fence at 6.7x the arithmetic maximum is a fence nothing could have tripped.
attainable_abstention_cause <- function(cutoff, range, direction) {
  bound <- if (identical(direction, "upper")) range$max else range$min
  multiple <- attainable_multiple(cutoff, range, direction)
  side <- if (identical(direction, "upper")) "maximum" else "minimum"
  list(
    reason = paste0(
      "the cutoff (", format(signif(cutoff, 4L)), ") is outside the attainable range, ",
      if (is.na(multiple)) {
        paste0("past an attainable ", side, " of ", format(signif(bound, 4L)))
      } else {
        paste0(format(signif(multiple, 3L)), "x the attainable maximum of ",
               format(signif(bound, 4L)))
      }
    ),
    hint = paste0("No respondent could reach it, so the rule would flag nobody whatever ",
                  "they answered -- a zero that is a property of the threshold rather ",
                  "than of the sample. The range is fixed here because ", range$basis,
                  ". Lower the threshold to something the score can reach, or cut a rule ",
                  "that places the cut among the scores rather than out from a centre.")
  )
}
