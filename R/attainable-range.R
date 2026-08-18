# The attainable range of a score, and what a cutoff outside it means.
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
# checked against it, whichever selector produced it. What the check then DOES depends on
# where the threshold came from, which is the next section.
#
# ---- the veto gives two answers, and the selector's family decides which ------
#
# A THRESHOLD IMPORTED FROM OUTSIDE THIS SAMPLE ABSTAINS. A published cut-off longer than
# the questionnaire, a chi-square quantile on more items than were asked, a conformal order
# statistic read off another sample's scores: each number was fixed elsewhere and this
# design cannot reach it, so the rule never applied here at all. `cutoff = NA` and every
# flag NA is the honest report, because a FALSE says the rule looked at the respondent and
# cleared them.
#
# A FENCE BUILT FROM THESE SCORES RESOLVES, and is marked rather than withdrawn. The robust
# fences read the median and the spread of the very respondents being judged, so a fence
# past the arithmetic maximum says this sample's tail is too heavy for the rule to call
# anybody unusual -- a finding about the sample, not a rule that could not run. Every scored
# respondent was measured against it and gets a genuine FALSE; an unscored one stays NA as
# under any other cut. Withdrawing it also drew a line where nothing changes: a fence
# landing exactly ON the attainable maximum resolves with zero flags, and one a thousandth
# higher would abstain, though the rule knows exactly as much in both cases.
#
# THE BRANCH IS KEYED ON THE REGISTRY'S `family` COLUMN. The families that resolve are the
# ones whose threshold is a function of the scores being cut -- `review_budget`,
# `shape_gap`, `robust_tail`. Every other family abstains, and so does any family added
# later: a rule whose number comes from elsewhere is the case the veto was built for, and
# defaulting a new one to the marker would let exactly that case through unannounced. Only
# `robust_tail` reaches the branch today, since a quantile, a knee and a spacing all land on
# an order statistic of the observed scores and so inside the range with them; the other two
# are named because the REASON covers them, not because the symptom does.
#
# ---- the grain is (index, scoring unit, design), not the index ---------------
#
# For the three indices that read their block, the bound is a property of the index AND the
# items it was taken over AND the sample: max LongString's is the scored item count of the
# SCORING UNIT, IRV's is fixed by the response lattice and by how many items the respondent
# answered, and classical Mahalanobis's is (n - 1)^2 / n. Since `by = "scale"` a scale cell
# and a survey cell have different bounds for the same index, and a survey-level bound
# inherited by a scale cell is wrong in the direction that abstains on thresholds
# respondents do reach. So the range is computed on the unit's own routed inputs, in the
# dispatcher, and travels on that column's diagnostics.
#
# WHERE RESPONDENTS DIFFER IT IS THE MAXIMUM OVER RESPONDENTS, NEVER A MEAN. A threshold is
# unattainable only if NO respondent could have reached it, so a mean would abstain on
# thresholds some respondents do reach.
#
# ---- what a bound must be, and why one end may be wider than reachable -------
#
# EXACT MEANS THE ARITHMETIC GUARANTEES IT: the value provably cannot leave the interval.
# Never an estimate, never a quantile of anything, never a number chosen because it looks
# right. The dispatcher below returns NULL for an index with no row, and such an index is
# simply not checked -- but ALL FOURTEEN SHIPPED INDICES HAVE ONE and a test asserts the
# roll-call, so a fifteenth cannot arrive without its bound being decided. That is
# deliberate: a column nobody chose to bound is indistinguishable, from the record, from a
# column nobody could bound.
#
# IT DOES NOT MEAN A RESPONDENT CAN REACH IT, and several bounds here are wider than the
# design allows: Mahalanobis's minimum of zero needs a respondent sitting exactly on the
# sample centroid, a person-total correlation of -1 needs a row that is an exact decreasing
# image of the item means, Laz.R's floor of zero sits well below the 1 / s its arithmetic
# permits, and no completion time is capped at all, so the honest ceiling for one is `Inf`.
# Erring wide costs nothing -- the veto declines to fire, which is what it must do unless the
# cut is CERTAINLY out of reach. Erring TIGHT is the failure this rule prevents: it withdraws
# or marks a cut respondents did reach, converting "this rule flagged nobody" into "this rule
# was not asked", the same substitution in the other direction.
#
# TEN OF THE FOURTEEN ARE FIXED BY ARITHMETIC rather than by the design. A correlation cannot
# leave [-1, 1] whatever block it was taken over, so those rows read no inputs and never
# withhold a bound. They are dispatched through the same per-unit path as the four that DO
# read the block, because a caller must not have to know which kind it asked for.

# Per index, the attainable range on one scoring unit's routed inputs: `min`, `max`, and
# `basis`, the sentence that says what fixed them. `d` is what the scorer is handed, so
# `$responses` is already the matrix this index reads and `$k` the SCORED column count.
# Held by NAME and resolved on use, as the scorer table is: a list of the functions
# themselves is evaluated where it is written and so depends on where in the file they are
# defined.
# Several indices share one entry where they share one bound AND one reason for it: the
# `basis` sentence is what a reader is given, so two indices may only share a row when the
# same sentence is true of both.
.cier_attainable_ranges <- c(cier_longstring           = "attainable_longstring",
                             cier_irv                  = "attainable_irv",
                             cier_mahalanobis          = "attainable_mahalanobis",
                             cier_psychsyn             = "attainable_within_person_r",
                             cier_psychant             = "attainable_within_person_r",
                             cier_person_total         = "attainable_within_person_r",
                             cier_even_odd             = "attainable_split_half",
                             cier_personal_reliability = "attainable_split_half",
                             cier_ht                   = "attainable_ht",
                             cier_autocorrelation      = "attainable_autocorrelation",
                             cier_gnormed              = "attainable_gnormed",
                             cier_lazr                 = "attainable_lazr",
                             cier_total_time           = "attainable_total_time",
                             cier_page_time            = "attainable_page_time")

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

# ---- the bounds arithmetic fixes, whatever the block ------------------------

# The within-person Pearson correlations: the synonym and antonym pair scores and the
# person-total correlation. Reported with the sign the kernel computes, so the careless
# tail is the low end for synonyms and person-total and the high end for antonyms, and the
# bound is the same [-1, 1] either way. What makes it EXACT rather than merely true of the
# definition is that the kernels clamp -- clamp_correlation() says why they must.
attainable_within_person_r <- function(d) {
  list(min = -1, max = 1,
       basis = "the score is a correlation, which cannot leave [-1, 1]")
}

# Even-odd consistency and personal reliability. Both report the Spearman-Brown corrected
# split-half correlation NEGATED, so that high is careless as everywhere else; the
# correction is unbounded below at r -> -1 and the kernel clamps it there, which is what
# closes the range.
attainable_split_half <- function(d) {
  list(min = -1, max = 1,
       basis = paste("the score is a negated Spearman-Brown corrected split-half",
                     "correlation, clamped, so it cannot leave [-1, 1]"))
}

# Ht. A ratio of the respondent's item/rest covariance to the largest that covariance can
# take under any rearrangement of their responses, so the Frechet bound closes it at both
# ends.
attainable_ht <- function(d) {
  list(min = -1, max = 1,
       basis = "Ht is a covariance ratio the Frechet bound holds inside [-1, 1]")
}

# Autocorrelation. The score is the largest ABSOLUTE lag correlation over the requested
# lags, so the floor is zero rather than -1 -- and it is exact, not a convenience: a lower
# fence below zero is as unreachable as an upper fence above one.
attainable_autocorrelation <- function(d) {
  list(min = 0, max = 1,
       basis = paste("the score is the largest absolute lag correlation, which cannot",
                     "leave [0, 1]"))
}

# Gnormed. The respondent's Guttman-error position sum over the largest sum any allocation
# of the same number of endorsed steps admits. Both are sums over the same integer
# positions, so the ratio is inside [0, 1] with no floating slack to clamp.
attainable_gnormed <- function(d) {
  list(min = 0, max = 1,
       basis = paste("Gnormed divides a respondent's Guttman-error position sum by the",
                     "largest the same number of endorsed steps admits, so it cannot",
                     "leave [0, 1]"))
}

# Laz.R. A count-weighted average of transition probabilities, so the CEILING IS 1 AND IS
# ATTAINED: any deterministic walk -- a straightliner, or any fixed repeating cycle -- puts
# every one of a row's transition counts in a single cell and scores exactly 1. That ceiling
# is what this row is for, since the adjusted boxplot's whisker passes it routinely: on
# gapped data an exact 1 is the modal score rather than an extreme, which is precisely what
# saturates the medcouple.
#
# THE FLOOR IS A CONTAINMENT BOUND AND NOTHING MORE. What a respondent can actually reach is
# 1 / s in the pooled anchor count, and only where (J - 1) is a whole multiple of s^2 -- at
# 44 items on five options the best any row can do is 0.2079 rather than 0.2 -- so there is
# no closed form to register. Registering 1 / s would also make the floor sample-referenced
# where the score is not, since s is pooled over the block. Zero is what the arithmetic
# guarantees, and this index is upper-tail, so it is never compared against.
attainable_lazr <- function(d) {
  list(min = 0, max = 1,
       basis = paste("the score is a count-weighted average of transition probabilities,",
                     "so it cannot leave [0, 1]"))
}

# Total completion time. THE FLOOR IS THE WHOLE POINT and `Inf` is the honest ceiling rather
# than a placeholder standing in for one: nothing caps how long a respondent may take, the
# index is cut on the LOW tail, and a bound the veto never compares against costs nothing to
# state truthfully. The floor is what the robust fences reach past -- completion times are
# right-skewed, so median - 3.5 MAD lands hundreds of seconds below zero on ordinary data,
# where it clears a whole sample no rule could have flagged. `check_seconds()` rejects a
# non-positive time, so zero is a floor the statistic approaches and never reaches.
attainable_total_time <- function(d) {
  list(min = 0, max = Inf,
       basis = "a completion time is a positive number of seconds with no upper limit")
}

# Rapid pages. The count runs over the respondent's own TIMED pages, so the bound over
# respondents is the largest number of pages anybody was timed on -- never the width of the
# matrix, because a page nobody was timed on is a page nobody could have raced. `NA` marks an
# untimed page for the kernel too, so the two cannot disagree about which pages count; the
# per-page item counts cannot be missing (check_items_per_page), so the page times alone
# decide. No timed page anywhere means nobody was scored, and the selector's own abstention
# is the more specific advice there.
attainable_page_time <- function(d) {
  # NROW(), never length(): the payload may arrive as a data.frame, where length() counts
  # COLUMNS, so a zero-row frame would walk into max() over nothing and abort on the NA that
  # comes back. The same emptiness in a matrix has length 0, which is how the two shapes
  # came to be handled differently.
  # rowSums(!is.na()) rather than the rowCounts() attainable_irv() uses: the payload may be
  # a data.frame, which rowCounts() refuses, and a page matrix is a handful of columns
  # against that one's hundreds -- so the logical copy the other case avoids is small here
  # and the coercion needed to avoid it would cost more than it saves.
  timed <- if (NROW(d$page_seconds) == 0L || NCOL(d$page_seconds) == 0L) {
    0L
  } else {
    as.integer(max(rowSums(!is.na(d$page_seconds))))
  }
  if (timed == 0L) {
    return(NULL)
  }
  list(min = 0, max = as.numeric(timed),
       basis = sprintf(paste("a rapid-page count cannot exceed the %d timed page%s the",
                             "most-timed respondent was shown"),
                       timed, if (timed == 1L) "" else "s"))
}

# Why a method that registers a bound produced none here, or NULL where saying so would be
# noise. One sentence per registered index, because each declines for its own reason and
# "unavailable" would say nothing actionable.
#
# ONLY MAHALANOBIS EARNS A SENTENCE, and the others earn silence for a reason rather than by
# omission. LongString, IRV and rapid pages withhold their bound exactly when NOBODY WAS
# SCORED -- no run was observed, no row answered two items, no page was timed -- and the
# evaluated-nobody veto already withdraws every cut on such a column with a more specific
# reason. Reporting a missing range there would add a second line about the same empty
# column, and this line only works if it stays rare enough to read. The ten arithmetic bounds
# read no inputs and so cannot withhold at all. Mahalanobis is the one case where the column
# IS scored and the check silently stops running.
attainable_withheld_reason <- function(method) {
  switch(
    method,
    cier_mahalanobis = paste("the block has missing responses, so the covariance is",
                             "estimated pairwise and the closed-form ceiling does not hold"),
    NULL
  )
}

# ---- the veto ----------------------------------------------------------------

# Whether a selector that landed outside the range ABSTAINS, as against resolving with the
# `fence_beyond_support` marker. Keyed on the registry's `family` column and stated as the
# families that resolve, so a family added later inherits the abstention: the imported
# threshold is the case the veto was built for, and defaulting a new family to the marker
# would let exactly that case through unannounced. The header says why the two answers
# differ.
.cier_sample_referenced_families <- c("review_budget", "shape_gap", "robust_tail")

range_veto_abstains <- function(family) {
  !family %in% .cier_sample_referenced_families
}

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

# How far past the bound the cut landed, in one clause. The realised multiplier goes in it
# where it exists, because that number is the whole finding: a fence at 6.7x the arithmetic
# maximum is a fence nothing could have tripped. Shared by both answers the veto gives, so
# a withdrawn cut and a kept one report the same arithmetic in the same words.
attainable_gap_phrase <- function(cutoff, range, direction) {
  upper <- identical(direction, "upper")
  bound <- format(signif(if (upper) range$max else range$min, 4L))
  multiple <- attainable_multiple(cutoff, range, direction)
  if (is.na(multiple)) {
    paste0("past an attainable ", if (upper) "maximum" else "minimum", " of ", bound)
  } else {
    paste0(format(signif(multiple, 3L)), "x the attainable maximum of ", bound)
  }
}

# Why an IMPORTED threshold outside the range withdrew, in the shape
# warn_selector_abstention() takes.
attainable_abstention_cause <- function(cutoff, range, direction) {
  list(
    reason = paste0("the cutoff (", format(signif(cutoff, 4L)),
                    ") is outside the attainable range, ",
                    attainable_gap_phrase(cutoff, range, direction)),
    hint = paste0("No respondent could reach it, so the rule would flag nobody whatever ",
                  "they answered -- a zero that is a property of the threshold rather ",
                  "than of the sample. The range is fixed here because ", range$basis,
                  ". Lower the threshold to something the score can reach, or cut a rule ",
                  "that places the cut among these scores rather than importing a number ",
                  "from elsewhere.")
  )
}

# What a DATA-DERIVED fence beyond the range says, for the rules that keep their cut.
# `reason` is deliberately absent, exactly as it is from conformal's unattainable-alpha
# payload: that key is what an unresolved cutoff renders from, and this cut resolved.
fence_beyond_support_cause <- function(cutoff, range, direction) {
  list(
    finding = paste0("the fence (", format(signif(cutoff, 4L)), ") is ",
                     attainable_gap_phrase(cutoff, range, direction)),
    hint = paste0("Every scored respondent was evaluated against it and none of them ",
                  "could have been flagged, so the zero burden is a property of the ",
                  "threshold rather than of the sample. The range is fixed here because ",
                  range$basis, ". The fence stands because it was built from these very ",
                  "scores: it says their tail is too heavy for the rule to call anybody ",
                  "unusual.")
  )
}
