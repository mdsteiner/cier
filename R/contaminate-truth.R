# The truth container: everything known about a contamination that a detector must not be
# able to read. The plan it is built from is in R/contaminate-plan.R, the public verb and
# its object in R/cier-contaminate.R.
#
# WHY IT IS ONE OBJECT. Truth smeared across a data object beside the responses makes the
# separation a convention -- there is nothing to drop, and no way to say what "without
# truth" would even mean. Here every truth quantity lives in one classed container, so the
# whole of it is dropped in one assignment, the scoring workflow's three inputs (the
# responses, the items and the administration order) hold no reference to it, and no cier
# verb accepts the container. That is what makes "scoring cannot reach truth" a property of
# the shapes rather than of the discipline of whoever wrote the loop.
#
# TWO MASKS, AND NEITHER IS DERIVED FROM THE OTHER AT USE TIME.
#   $applied  B -- the mechanism was applied to this cell.
#   $changed  C -- and the value it wrote differs from the one that was there.
# C is primary for anything that scores a detector: a replacement reproducing the original
# response is careless behaviour that left no trace, and no response-pattern index can see
# it. B is what a cell-masking ceiling masks, because masking C would make the missingness a
# function of the value that used to be in the cell -- under a replacement drawn from the
# item's own marginal a cell survives with probability p_y, so common categories survive
# preferentially and the retained item mean shifts. The gap between them is not negligible:
# uniform replacement leaves a selected cell unchanged with probability 1/k, and marginal
# replacement with probability sum(p_c^2), which on a floor-heavy item approaches one in
# two. Both are recorded; $selected reports the realised counts and the realised
# sum(p_hat_c^2) so the gap is measured on the data rather than assumed.
#
# A CELL THAT WAS ALREADY MISSING IS OUTSIDE BOTH MASKS BY DEFAULT, because writing into it
# is a SECOND manipulation. It changes the missingness mechanism at the same time as the
# carelessness, and the two are then confounded: the run hands back observed cells that were
# never answered, the listwise-complete row count moves with prevalence (measured: three rows
# to twenty-seven on one archived-shaped battery), and because missing -> observed counts as
# changed it moves the changed-cell prevalence, the changed-person set and every recall figure
# built on them. `preserve_missing = FALSE` lets the mechanism write there, for a caller who
# wants a careless respondent to answer every item its run covers, and $preserve_missing
# records which reading was used. The mechanism writes over the whole span either way and the
# gaps are put back after, so an answered cell carries the value the mechanism would have
# written wherever the gaps sit. The clean-row transformations (R/perturb.R) have always
# skipped a gap, so the default is also what makes the two layers agree.
#
# THE REALISED EXTENTS DIVIDE BY THE CELLS THAT CARRY A RESPONSE, not by the column count:
# the respondent's answered cells where the gaps are preserved, every column where they are
# overwritten. Dividing by the column count would report a full-extent run as less than full
# on a battery with gaps, which confounds the extent manipulation with the missingness -- and
# the denominator is a per-respondent quantity, so it is recorded ($contaminable) rather than
# left to be re-derived. A COLUMN NO ADMINISTRATION ORDER RECORDS IS A DIFFERENT GAP and is
# NOT taken out of the denominator: it shortens the run for everyone equally, and reporting
# that in the realised extent is what the layout contract asks for. The two cell PREVALENCES
# keep the n x k denominator: they describe a share of the matrix a reader holds, where an
# extent is the realised level of a per-respondent manipulation.
#
# BOTH EXTENTS ARE REPORTED UNDER BOTH MASKS. Extent is the manipulation, so the unqualified
# name is the applied one. The `_changed` counterpart is the share that left a trace, and it
# is what a truth-informed benchmark ranks on: a rule scored against cells the mechanism
# rewrote to their own value is scored against work no index could see.
#
# THE PERTURBATION MASKS ARE HERE AND ARE NOT PART OF EITHER CELL MASK. A response style or
# a slip is something a CLEAN respondent did, so it belongs to the baseline rather than to the
# contamination: $clean is the perturbed matrix, both cell masks are computed against it, and
# $perturb records per family who carried it and which of their cells the transformation ran
# on and moved. A slipped cell is a CHANGED cell that is not carelessness, so folding it into
# C would put it into every sensitivity and precision figure computed from C. Nothing that
# scores a detector reads $perturb, and the separation is structural for the same reason the
# rest of this container is: there is one slot to not read.
#
# $damage does not read $clean, and truth_damage() below owns why: it answers what the call
# did to the data the CALLER handed in, and a transformation is part of what the call did.
# $selection$anchor is taken on that same supplied matrix, for its own reason (R/cier-
# contaminate.R): selection must not be contaminated by the shift it is selecting for.
#
# THE PLANTING ORDER IS A TRUTH OBJECT. One replicate is scored twice, once with the
# administration order recovered and once with it lost, and in the lost pass the order on
# the public return says only that it is gone. The realised extents must not be recoverable
# from that, so the order the run was planted in stays here.
#
# THE ROW-ALIGNMENT CONTRACT, which is why no arm can build a changed cell out of two
# different respondents' rows. The API carries no respondent identifier -- row position is
# the only identity available -- so the property is stated over rows: any second matrix a
# mechanism substitutes from has the same row count and the same row order as the base
# matrix, row i is the same administration in both, the caller declares that alignment, and
# $rows records the declaration -- `self` where every value was written by a mechanism,
# `donor` where some were substituted from that second matrix. Between-person substitution
# would record ordinary between-person variation as damage, and every quantity built on the
# changed-cell set would inherit it.

# The single cier_truth constructor. A one-arm call promotes that arm's fields onto the
# container, so the common case reads flat.
new_cier_truth <- function(spine, arms) {
  base <- c(spine, list(arms = arms))
  if (length(arms) == 1L) {
    base <- c(base, arms[[1L]])
  }
  structure(base, class = "cier_truth")
}

# Cross-check a truth container. Raises cier_error_input on a violation; returns the
# container invisibly.
validate_cier_truth <- function(x, call = rlang::caller_env()) {
  expected <- c("clean", "careless", "onset", "offset", "length", "complete",
                "preserve_missing", "contaminable", "selection", "perturb", "rows",
                "scales", "digest", "replicate", "seed", "grid", "arms")
  if (length(x$arms) == 1L) {
    expected <- c(expected,
                  c("mechanism", "extent", "layout", "order", "applied", "changed",
                    "applied_by", "e_person", "e_person_changed", "e_scale",
                    "e_scale_changed", "e_scale_reason", "selected", "prevalence",
                    "damage"))
  }
  if (!inherits(x, "cier_truth") || !identical(names(x), expected)) {
    cier_abort(
      "cier_error_input",
      c("Invalid {.cls cier_truth} object: the field set changed.",
        "i" = "{.fn cier_contaminate} builds this container; do not edit it by hand."),
      data = list(arg = "x"), call = call
    )
  }
  if (!isTRUE(x$rows$source %in% c("self", "donor")) || !isTRUE(x$rows$aligned)) {
    cier_abort(
      "cier_error_input",
      c("Invalid {.cls cier_truth} object: the row alignment is not declared.",
        "i" = "A mechanism substituting from a second matrix needs that matrix to \\
               carry the same respondents in the same row order, declared by the \\
               caller."),
      data = list(arg = "x"), call = call
    )
  }
  invisible(x)
}

# ---- the two masks -----------------------------------------------------------

# B, in ITEM space. At full extent every cell of a selected respondent is affected, which is
# what makes the administration order inert there -- including for a respondent whose
# positions were not recorded, who is fully contaminable. Under a sustained onset the
# comparison is one vectorised statement against the position mask, with the per-respondent
# onset recycling down each column.
#
# THE MASK IS NEVER GATHERED INTO PRESENTED SPACE AND SCATTERED BACK. That round trip is an
# identity only where every column carries a position and the sequence is no longer than the
# matrix; anywhere else it silently drops the columns the trip cannot carry, so the realised
# extent sags and the restoration identity fails.
contaminate_applied <- function(careless, onset, offset, position, extent, labels) {
  applied <- if (identical(extent, "full")) {
    matrix(careless, length(careless), ncol(position))
  } else {
    on <- onset
    on[!careless] <- NA_integer_
    inside <- !is.na(position) & position >= on & position <= offset
    inside[is.na(inside)] <- FALSE
    inside
  }
  # The responses' own dimnames, so a caller can pull a mask column by item name.
  dimnames(applied) <- labels
  applied
}

# C = B and the value moved. NA-safe by the convention this container keeps throughout:
# observed -> missing and missing -> observed are changes, missing -> missing is not.
contaminate_changed <- function(applied, clean, contaminated) {
  moved <- (is.na(clean) != is.na(contaminated)) |
    (!is.na(clean) & !is.na(contaminated) & clean != contaminated)
  applied & moved
}

# ---- what the masks imply ----------------------------------------------------

# The per-row cell counts every other summary is built from, taken once. Four of them read
# the same two counts, and the masks are the largest objects an arm holds.
truth_counts <- function(applied, changed) {
  list(applied = rowSums(applied), changed = rowSums(changed))
}

# The cells a mechanism could have written in each respondent, at both grains: the columns
# they answered, or every column where `observed` is NULL because the gaps are being
# overwritten. It is the denominator of every realised extent (see the header), it does not
# vary between arms, and the container reports it as $contaminable.
contaminate_contaminable <- function(clean, observed, scales) {
  n <- nrow(clean)
  person <- if (is.null(observed)) rep.int(as.double(ncol(clean)), n) else rowSums(observed)
  names(person) <- rownames(clean)
  scale <- if (is.null(scales)) {
    NULL
  } else if (is.null(observed)) {
    # Every column is contaminable, so the scale's item count stands for every respondent.
    matrix(rep(lengths(scales), each = n), n, length(scales),
           dimnames = list(rownames(clean), names(scales)))
  } else {
    scale_row_counts(observed, scales)
  }
  list(person = person, scale = scale)
}

# One matrix's per-scale row counts, respondent by scale, carrying the scale names.
scale_row_counts <- function(m, scales) {
  counts <- vapply(scales, function(cols) {
    as.numeric(rowSums(m[, cols, drop = FALSE]))
  }, numeric(nrow(m)))
  matrix(counts, nrow(m), length(scales),
         dimnames = list(rownames(m), names(scales)))
}

# Realised per-person extent, under one mask: the share of the respondent's contaminable
# cells the run reached. Zero on a respondent nobody planted anything in, which is a fact
# about them rather than a value nothing could be computed for -- but NA on one who answered
# nothing at all, since a share of no cells is not a number.
truth_e_person <- function(count, contaminable) {
  out <- count / contaminable
  out[contaminable == 0] <- NA_real_
  out
}

# Realised per-scale extent under each mask, one column per scale. This is the quantity a
# scale-level screening decision acts on and the one a presentation layout moves: blocking
# lands the whole run inside a scale or two, interleaving spreads it over all of them at an
# identical total. NULL with a reason where the items declare no scale key -- never an error,
# because a battery of unlabelled columns is a battery this can say nothing about, not a
# mistake.
truth_e_scale <- function(applied, changed, contaminable, scales) {
  if (is.null(scales)) {
    return(list(applied = NULL, changed = NULL,
                reason = "The `items` frame declares no usable `scale` column."))
  }
  list(applied = truth_scale_share(applied, contaminable, scales),
       changed = truth_scale_share(changed, contaminable, scales),
       reason = NA_character_)
}

# One mask's per-scale share of the contaminable cells, respondent by scale.
truth_scale_share <- function(mask, contaminable, scales) {
  out <- scale_row_counts(mask, scales) / contaminable
  out[contaminable == 0] <- NA_real_
  out
}

# Realised prevalence at both levels, and under both masks. The person-level figure under C
# counts respondents with at least one CHANGED cell -- the primary set, and the one a
# detector could in principle see; the planted share is what was asked for.
truth_prevalence <- function(counts, target, n, k) {
  cells <- as.double(n) * k
  c(planted = target / n,
    person_applied = sum(counts$applied > 0L) / n,
    person_changed = sum(counts$changed > 0L) / n,
    cell_applied = sum(counts$applied) / cells,
    cell_changed = sum(counts$changed) / cells)
}

# The per-item collision probability sum_c p_hat_c^2 on the matrix a replacement is drawn
# from: the share of selected cells such a replacement would leave unchanged. It
# is the quantity that decides how far C falls short of B, and it rises sharply on a peaked
# item, which is exactly the shape a floor-heavy symptom item has.
truth_collision <- function(drawn_from) {
  apply(drawn_from, 2L, function(column) {
    observed <- column[!is.na(column)]
    if (length(observed) == 0L) {
      return(NA_real_)
    }
    sum((tabulate(match(observed, sort(unique(observed)))) / length(observed))^2)
  })
}

# The realised selection counts, per arm and per item. Reported rather than assumed: the
# case a small selected count meets a peaked marginal is where B and C come apart most, and
# it has to be visible on the object to be checked at all.
truth_selected <- function(applied, counts, collision) {
  per_item <- colSums(applied)
  # Both readings of "nothing to average over" -- no cell was selected, and no item's
  # marginal could be estimated -- report the same NA, never one NA and one NaN.
  scored <- per_item > 0L & !is.na(collision)
  weighted <- if (any(scored)) {
    stats::weighted.mean(collision[scored], per_item[scored])
  } else {
    NA_real_
  }
  # Cell totals are counts, so they stay integer: rowSums() hands back doubles.
  list(cells = as.integer(sum(counts$applied)),
       changed = as.integer(sum(counts$changed)), per_item = per_item,
       collision = collision, expected_unchanged = weighted)
}

# ---- the damage block --------------------------------------------------------

# What the call did to the data, the matrix as supplied against the contaminated copy, in five
# descriptive quantities: how far the item means moved, how far the item SDs moved, how the
# mean inter-item correlation moved, how far the item pair correlations moved on average
# REGARDLESS OF SIGN, and the worst single pairwise correlation change. It is what makes
# crossed arms readable -- a mechanism that preserves every marginal and destroys the
# covariance structure is invisible in the first two and obvious in the last three.
#
# THE SIGNED MEAN AND THE MEAN ABSOLUTE CHANGE ARE BOTH CARRIED, BECAUSE SIGNED CHANGES
# CANCEL. A mechanism that raises as many pairs as it lowers moves the MEAN correlation
# barely at all while moving every pair a long way, so the signed figure alone reports
# nothing on straightlining or on alternation. And the mean absolute change against the
# maximum is a CONCENTRATION measure -- it is the only thing here that separates a mechanism
# moving every pair a little (item-marginal random) from one moving a few pairs a lot
# (straightlining). Either number alone confuses the two.
#
# Derived from the clean copy, so it is a truth object and never appears on a public return.
# A public verb comparing a screened data set against an unscreened one would be the same
# thing wearing a convenience API, and it would be reporting a difference no user can act on
# without the ground truth this container holds.
#
# It stops at these five. A single compressed damage scalar would be a package invention
# competing with the outcomes a study registers for itself.
#
# IT COMPARES AGAINST THE MATRIX AS SUPPLIED, which is the one comparison here NOT taken
# against the clean copy the two cell masks are computed against. A caller asking what the
# call did to their data means from where they started, so the block answers for the whole
# call -- the clean-row transformations and the contamination together. Against the perturbed
# copy a transformation that rewrote every clean answer would report no damage at all, since
# the copy already carries what it wrote. To read the contamination alone, run the same call
# with no `perturb`: the substreams keep the careless set, the onsets and the applied mask
# bit-identical, so the two damage blocks are a paired contrast. That pairs WHO and WHERE, not
# always WHAT: `marginal` and `permute` draw from the clean copy, which IS the perturbed one,
# so those two -- and any mixture holding one -- plant different values in the two runs.
#
# The supplied matrix's own half of every comparison is taken ONCE for the whole call
# (truth_moments) and handed in: it is the same matrix in every arm, and its pairwise
# correlation matrix is the most expensive thing the block computes.
truth_damage <- function(supplied, new) {
  means <- abs_shift(matrixStats::colMeans2(new, na.rm = TRUE) - supplied$mean)
  sds <- abs_shift(matrixStats::colSds(new, na.rm = TRUE) - supplied$sd)
  r_shift <- truth_correlation_shift(supplied, new)
  c(mean_shift_max = means[["max"]], mean_shift_mean = means[["mean"]],
    sd_shift_max = sds[["max"]], sd_shift_mean = sds[["mean"]],
    inter_item_r_change = r_shift[["mean"]],
    inter_item_r_change_abs = r_shift[["abs_mean"]],
    pairwise_r_change_max = r_shift[["max"]])
}

# The damage block's half of the comparison: item means and SDs, and the item pair
# correlations. Identical in every arm, so it is computed once per call. It is kept apart
# from truth_collision() because the two are taken on DIFFERENT matrices -- these moments on
# the matrix as supplied, the collision probabilities on the copy a replacement was actually
# drawn from.
truth_moments <- function(supplied) {
  pairs <- upper.tri(matrix(0, ncol(supplied), ncol(supplied)))
  list(mean = matrixStats::colMeans2(supplied, na.rm = TRUE),
       sd = matrixStats::colSds(supplied, na.rm = TRUE),
       pairs = pairs,
       r = suppressWarnings(stats::cor(supplied, use = "pairwise.complete.obs"))[pairs])
}

# The worst and the typical absolute shift over the items one could be taken on. An item
# both matrices cannot summarise -- an all-missing column -- leaves both figures rather
# than turning the whole block into NA.
abs_shift <- function(x) {
  x <- abs(x[is.finite(x)])
  if (length(x) == 0L) c(max = NA_real_, mean = NA_real_) else c(max = max(x),
                                                                 mean = mean(x))
}

# The signed mean, the mean absolute and the worst change over the item pairs both matrices
# can correlate. A pair one of them cannot -- a column contamination made constant, a pair
# with no complete case left -- drops out of all three summaries rather than propagating NA
# through the block, and a call whose every pair drops out reports NA rather than a number
# over nothing.
truth_correlation_shift <- function(supplied, new) {
  new_r <- suppressWarnings(stats::cor(new, use = "pairwise.complete.obs"))[supplied$pairs]
  delta <- new_r - supplied$r
  delta <- delta[is.finite(delta)]
  if (length(delta) == 0L) {
    return(c(mean = NA_real_, abs_mean = NA_real_, max = NA_real_))
  }
  c(mean = mean(delta), abs_mean = mean(abs(delta)), max = max(abs(delta)))
}

# ---- printing ----------------------------------------------------------------

# One bullet per arm: how many cells it applied a mechanism to, how many of them moved, and
# the mean realised extent over the careless set. The arm label is interpolated as a VALUE,
# never pasted into the template, so a layout the caller named with a brace stays literal.
truth_print_arms <- function(x) {
  for (i in seq_along(x$arms)) {
    arm <- x$arms[[i]]
    label <- names(x$arms)[[i]]
    applied <- arm$selected$cells
    changed <- arm$selected$changed
    # A mean over nobody is not a number, and there are two ways to have nobody. At zero
    # prevalence there is no extent to report at all. Where everybody careless answered
    # nothing there is none either -- a respondent with no contaminable cell has no share to
    # take -- and the average is over the ones who do have one, since without the `na.rm` a
    # single unanswered row printed the whole arm as NA.
    reached <- arm$e_person[x$careless]
    extent <- if (!any(x$careless)) {
      "nobody careless"
    } else if (any(is.finite(reached))) {
      sprintf("mean extent %.2f", round(mean(reached, na.rm = TRUE), 2))
    } else {
      "nobody with a contaminable cell"
    }
    cli::cli_li("{label}: {applied} cells applied, {changed} changed, {extent}.")
  }
}

#' Print a contamination truth container
#'
#' Summarizes what [cier_contaminate()] planted: the careless set, the arms, and how many
#' cells each arm applied a mechanism to and actually changed.
#'
#' @param x A `cier_truth` container, from `cier_contaminate(...)$truth`.
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_truth <- function(x, ...) {
  n <- length(x$careless)
  n_careless <- sum(x$careless)
  pct <- sprintf("%.1f", round(100 * n_careless / n, 1))
  coverage <- if (x$complete) "fully recorded" else "partly recorded"
  n_arms <- nrow(x$grid)
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier_contaminate truth")
    cli::cli_text("Careless: {n_careless} of {n} respondents ({pct}%), \\
                   replicate {x$replicate}.")
    cli::cli_text("Sequence: {x$length} presented positions, {coverage}.")
    # Said only where there were gaps, and said at all because the reading decides the
    # applied count printed below it: a reader cannot see which one was used from a cell
    # total alone.
    gaps <- sum(is.na(x$clean))
    if (gaps > 0L) {
      reading <- if (x$preserve_missing) {
        "left missing and outside both cell masks"
      } else {
        "overwritten wherever a run covered them"
      }
      cli::cli_text("Missing responses: {gaps} cell{?s} in the clean copy, {reading}.")
    }
    cli::cli_text("Arms ({n_arms}):")
    cli::cli_ul()
    truth_print_arms(x)
    cli::cli_end()
    if (!is.null(x$perturb)) {
      families <- names(x$perturb)
      counts <- vapply(x$perturb, function(rec) sum(rec$respondent), integer(1L))
      cli::cli_text("Clean-row transformations (not careless), respondents carrying each: \\
                     {paste(families, counts, collapse = ', ')} -- masks in $perturb.")
    }
    cli::cli_text("Cell truth: $applied (the mechanism ran here), $changed (and the \\
                   value moved).")
    cli::cli_text("Never hand this container to a scoring function -- it holds the \\
                   clean copy and the planting order.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
