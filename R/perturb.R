# Transformations applied to CLEAN rows: response styles, and intermittent inattention.
# The spec constructor and its print method are the package's one public door to them; the
# application kernel below is shared by cier_simulate() and cier_contaminate().
#
# STRUCTURALLY OUTSIDE THE CARELESS TRUTH, AND THAT IS THE WHOLE DESIGN. A perturbed
# respondent is not careless and is never counted as careless in any truth quantity. The
# transformation runs AFTER generation and BEFORE careless selection, so the clean copy a
# detector is scored against is the PERTURBED matrix -- that is the baseline -- and the
# perturbation masks sit beside it in their own slot. Routing either family through the
# mechanism dispatcher would put its cells into the applied and changed masks, and every
# sensitivity and precision figure computed from those masks would then be counting a
# transformation nobody called careless.
#
# A SLIP IS NOT A STYLE, and the difference is why both exist. A style is a DIRECTIONAL
# shift, so an extreme responder is perfectly consistent and the consistency family cannot
# see them; a slip inflates within-person inconsistency WITHOUT moving the mean, which is
# exactly the signal that family reads.
#
# ONE SUBSTREAM PER FAMILY, KEYED ON THE FAMILY LABEL AND THE REPLICATE, and zero draws from
# the main stream. Off one sequential stream, dropping a family would move every later
# family's draws and the careless set behind them -- so WHICH FAMILIES WERE REQUESTED would
# decide who becomes careless. With a substream each, an unperturbed call, a slip-prone call
# and a response-style call at one seed share a bit-identical careless set, onset set and
# applied mask, and clean copies differing by nothing but the transformation each asked for
# -- which is what makes them a paired contrast by construction rather than by a
# reproducibility argument. It holds for a SEEDED call: with no seed there is no substream to
# derive, and every draw comes off the ambient stream in run order as everywhere else.
#
# DEFINED ON RESPONSES, NOT ON THE LATENT TRAIT. Perturbing the trait before categorising is
# sharper, but a donor row has no trait, and taking any clean matrix whatever is the point of
# cier_contaminate(). The cost is stated where a user reads it: what the transformation
# models is response noise, not an inattentive-but-careful respondent.

# The four families and the knobs each takes. Response styles shift one category with
# probability `prob`; the slip family is rate-parameterised per item and takes a kind and a
# run length as well.
perturb_families <- function() {
  c("acquiescent", "extreme", "midpoint", "slip")
}

perturb_style_families <- function() {
  c("acquiescent", "extreme", "midpoint")
}

perturb_knob_names <- function() {
  list(acquiescent = c("prevalence", "prob"),
       extreme = c("prevalence", "prob"),
       midpoint = c("prevalence", "prob"),
       slip = c("prevalence", "rate", "kind", "burst"))
}

perturb_slip_kinds <- function() {
  c("reverse", "noise")
}

# ---- the spec ----------------------------------------------------------------

# Validate and fill one family's knob list. The defaults are conventions rather than
# estimates -- no study registers a response-style prevalence -- so `prevalence` has none and
# must be named.
perturb_check_family <- function(given, family, call) {
  arg <- paste0("cier_perturb(", family, ")")
  if (!is.list(given) || length(given) == 0L) {
    cier_abort(
      "cier_error_input",
      "{.arg {arg}} must be a named list of knobs, starting with {.field prevalence}.",
      data = list(arg = family), call = call
    )
  }
  check_unique_names(names(given), arg, call)
  reject_unknown_keys(names(given), perturb_knob_names()[[family]], arg, "knob", call)
  spec <- if (identical(family, "slip")) {
    utils::modifyList(list(rate = 0.1, kind = "reverse", burst = 1L), given)
  } else {
    utils::modifyList(list(prob = 0.4), given)
  }
  check_number(spec$prevalence, paste0(arg, "$prevalence"), lower = 0, upper = 1,
               call = call)
  if (identical(family, "slip")) {
    check_number(spec$rate, paste0(arg, "$rate"), lower = 0, upper = 1, call = call)
    spec$kind <- check_choice(spec$kind, paste0(arg, "$kind"), perturb_slip_kinds(), call)
    check_count(spec$burst, paste0(arg, "$burst"), call = call)
    spec$burst <- as.integer(spec$burst)
    spec[c("prevalence", "rate", "kind", "burst")]
  } else {
    check_number(spec$prob, paste0(arg, "$prob"), lower = 0, upper = 1, call = call)
    spec[c("prevalence", "prob")]
  }
}

#' Describe transformations applied to clean rows
#'
#' Builds the `perturb =` specification [cier_simulate()] and [cier_contaminate()] take: a
#' prevalence and a parameter set for each transformation family you want applied to
#' *clean* respondents. These are not careless responding and are never counted as
#' careless -- they are the plausible **false positives** an index may pick up, so a
#' screening rule can be measured for specificity as well as sensitivity.
#'
#' @details
#' **Two families, and a slip is not a style.** A response style is a *directional* shift:
#' an extreme responder is perfectly **consistent**, so a consistency index does not see
#' them, but on a balanced scale their raw shift becomes an inconsistency once the
#' reverse-keyed items are reflected. Intermittent inattention is the mirror image -- a
#' slip inflates within-person inconsistency **without moving the mean**, which is exactly
#' the signal the consistency family reads. Both exist because neither substitutes for the
#' other.
#'
#' **The three response styles** shift a response one category with probability `prob`:
#' `acquiescent` toward the largest option (agreement with the item as printed, so it is a
#' raw-scale phenomenon and is applied before any key reversal), `extreme` one step away
#' from the item's midpoint, `midpoint` one step toward it. Both hold at either parity of
#' the option count: at an even count there is no exact midpoint, so the two central
#' options do not move under `midpoint`, and at an odd count a response sitting exactly on
#' the midpoint takes a drawn direction under `extreme`. A shift never leaves the item's
#' range.
#'
#' **Intermittent inattention** -- a careful respondent with sporadic lapses. Two of its
#' knobs are easy to conflate and both are settable: `prevalence` is the share of
#' *respondents* who are slip-prone, and `rate` is how often a slip-prone person slips
#' *per item*. Slips are drawn per item, not per person. `kind = "reverse"` is the missed
#' negation -- a slipped reverse-keyed item is replaced by its reflection, the
#' best-documented reading slip in questionnaire research, and it needs no item semantics
#' beyond the keying. **It is a complete no-op on a forward-keyed instrument**, which is
#' why `kind = "noise"` exists beside it rather than beneath it: an undirected one-category
#' perturbation works on any battery, keyed or not. `burst` governs whether slips arrive
#' independently per item (`1`, the default) or in short runs; a run is defined over the
#' **presented** sequence, so it composes with the administration order.
#'
#' **Defined on responses, not on the latent trait.** Perturbing the trait before
#' categorising would be sharper, but it is unavailable on donor rows -- real archived
#' responses have no trait to perturb -- and taking any clean matrix whatever is the point
#' of [cier_contaminate()]. So what this models is *response noise in an otherwise careful
#' respondent*, not an inattentive-but-careful respondent, and any specificity figure read
#' off it should be reported with that caveat.
#'
#' **One family at a time is the shape that answers a question.** Nothing stops you asking
#' for several at once, and on a data set meant to look real you should. But a *contrast* --
#' does screening flag these respondents? -- wants one family against `perturb = NULL` at
#' one seed, because the two then share a clean copy, a careless set and a draw stream and
#' the difference between them carries no Monte-Carlo noise at all. A call applying two
#' families at once cannot tell you which one an index reacted to.
#'
#' **What it does to the rest of the call.** The transformation runs after the clean data
#' exists and before careless selection, so the clean copy in the truth container is the
#' *perturbed* matrix -- that is the baseline every detector is scored against -- and the
#' per-family masks sit beside it. [cier_contaminate()]'s `$truth$damage` block is taken
#' against the matrix you supplied instead, so there it reports the transformation and the
#' contamination together.
#' Draws are independent across families and across
#' carelessness: a respondent may be both acquiescent and slip-prone, and a perturbed
#' respondent may also be selected as careless, which under a partial extent is realistic
#' because their uncorrupted prefix is real behaviour. Each family draws on its own
#' substream, so adding or dropping one moves no other family's draws and moves neither the
#' careless set nor the onsets.
#'
#' @section Outside the evidence base:
#' Neither family is scored by the evidence base behind this package's defaults. The
#' package supplies the transformation; nothing published here measures how any index or
#' cut-off rule responds to it. Treat a specificity figure read off it as a description of
#' your own data, not as a calibrated property.
#'
#' @param acquiescent,extreme,midpoint Optional named lists for the three response styles:
#'   `prevalence` (share of respondents with the style, required) and `prob` (per-response
#'   shift probability, default 0.4).
#' @param slip Optional named list for intermittent inattention: `prevalence` (share of
#'   respondents who are slip-prone, required), `rate` (per-item slip probability for a
#'   slip-prone person, default 0.1), `kind` (`"reverse"` or `"noise"`, default
#'   `"reverse"`) and `burst` (slip run length over the presented sequence, default 1 --
#'   independent slips).
#'
#' @return A `cier_perturb_spec` object: pass it as `perturb =` to [cier_simulate()] or
#'   [cier_contaminate()].
#'
#' @seealso [cier_contaminate()] and [cier_simulate()], which take the result.
#' @export
#' @examples
#' spec <- cier_perturb(
#'   acquiescent = list(prevalence = 0.05, prob = 0.4),
#'   slip        = list(prevalence = 0.02, rate = 0.10, kind = "reverse")
#' )
#' spec
#'
#' items <- data.frame(scale = rep(c("E", "A"), each = 5L), max = 5,
#'                     reverse_keyed = rep(c(FALSE, TRUE), 5L))
#' clean <- matrix(sample.int(5L, 40L * 10L, replace = TRUE), 40L, 10L)
#' out <- cier_contaminate(clean, items, perturb = spec, seed = 1)
#'
#' # The perturbed cells are truth, and they are not careless.
#' colSums(out$truth$perturb$slip$changed)
cier_perturb <- function(acquiescent = NULL, extreme = NULL, midpoint = NULL,
                         slip = NULL) {
  call <- rlang::current_env()
  given <- list(acquiescent = acquiescent, extreme = extreme, midpoint = midpoint,
                slip = slip)
  given <- given[!vapply(given, is.null, logical(1L))]
  if (length(given) == 0L) {
    cier_abort(
      "cier_error_input",
      c("{.fn cier_perturb} needs at least one family.",
        "i" = "Name one of {.val {perturb_families()}} with its knobs, or leave \\
               {.arg perturb} at {.code NULL}."),
      data = list(arg = "perturb"), call = call
    )
  }
  for (family in names(given)) {
    given[[family]] <- perturb_check_family(given[[family]], family, call)
  }
  structure(given[perturb_families()[perturb_families() %in% names(given)]],
            class = "cier_perturb_spec")
}

#' Print a clean-row transformation spec
#'
#' Summarizes what [cier_perturb()] will apply: one line per family, with its prevalence
#' and its parameters.
#'
#' @param x A `cier_perturb_spec` object from [cier_perturb()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_perturb_spec <- function(x, ...) {
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier_perturb")
    cli::cli_ul()
    for (family in names(x)) {
      spec <- x[[family]]
      pct <- sprintf("%.1f", round(100 * spec$prevalence, 1))
      detail <- if (identical(family, "slip")) {
        sprintf("rate %g per item, kind %s, burst %d", spec$rate, spec$kind, spec$burst)
      } else {
        sprintf("shift probability %g", spec$prob)
      }
      cli::cli_li("{family}: {pct}% of respondents -- {detail}.")
    }
    cli::cli_end()
    cli::cli_text("Applied to clean rows, before careless selection. Never counted as \\
                   careless: the masks live in the truth container's $perturb slot.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}

# Accept the argument the two verbs take: NULL, or a spec. A bare list is refused rather
# than coerced -- the constructor is what catches a mistyped family name, and a
# transformation that quietly did not happen is the failure it exists to prevent.
check_perturb <- function(perturb, arg = "perturb", call = rlang::caller_env()) {
  if (is.null(perturb) || inherits(perturb, "cier_perturb_spec")) {
    return(perturb)
  }
  cier_abort(
    "cier_error_input",
    c("{.arg {arg}} must come from {.fn cier_perturb}.",
      "i" = "The families take different parameters, so a bare list would let a \\
             mistyped family name become a transformation that quietly did not happen."),
    data = list(arg = arg), call = call
  )
}

# Whether a spec carries the one family that reads item polarity: a `reverse` slip reflects
# the item it lands on, where every other family is defined on the raw categories or on the
# item's own midpoint. Asked before the run, so an instrument whose key nobody exported is
# refused only for the transformation that actually needs one.
perturb_reflects_items <- function(spec) {
  identical(spec$slip$kind, "reverse")
}

# A burst run is defined over the presented sequence, so a call laying that sequence out more
# than one way has more than one answer and no reason to prefer either. One perturbed clean
# copy per call is what makes crossed arms a paired contrast; resolving the runs against an
# arbitrary arm would break that quietly, so it is refused. Independent slips (the default)
# read no sequence and cross freely.
perturb_check_layouts <- function(spec, n_layouts, call) {
  burst <- spec$slip$burst %||% 1L
  if (burst > 1L && n_layouts > 1L) {
    cier_abort(
      c("cier_error_perturb_layout", "cier_error_input"),
      c("A slip {.field burst} above 1 cannot be crossed with {n_layouts} layouts.",
        "x" = "A run is defined over the presented sequence, and the arms lay that \\
               sequence out differently.",
        "i" = "Every arm shares one perturbed clean copy, so leave {.field burst} at 1 \\
               here, or run one layout per call."),
      data = list(arg = "perturb", observed = burst), call = call
    )
  }
  invisible(NULL)
}

# ---- applying a family -------------------------------------------------------

# Which respondents carry a family, as an exact count rather than a per-person coin flip,
# and balanced across replicates by the same rule the careless count takes -- so a caller
# looping over replicates gets an average realised share that converges on `prevalence`
# here too, rather than one that rounds the same way forever.
perturb_draw_rows <- function(n, prevalence, replicate) {
  count <- contaminate_target_count(n, prevalence, replicate)
  if (count <= 0L) integer(0L) else sort(sample.int(n, count))
}

# One category toward `target`, and never out of the item's range. A cell already within
# half a category of the target does not move -- which is what makes `midpoint` a no-op on
# the two central options of an even-width item, where the midpoint sits between them.
perturb_step <- function(y, target, mins, maxs) {
  step <- sign(target - y)
  step[abs(target - y) < 1] <- 0
  pmin(pmax(y + step, mins), maxs)
}

# A response style's replacement values over the selected cells. Acquiescence is agreement
# with the item AS PRINTED, so it moves toward the largest option on the raw scale and does
# not read keying; the other two are defined against the item's own midpoint and so hold at
# either parity. `extreme` needs a direction where a response sits exactly on an odd-width
# item's midpoint, and draws one there -- one variate per selected cell, drawn in one call
# so the count does not depend on the data.
perturb_style_values <- function(family, y, mins, maxs) {
  mid <- (mins + maxs) / 2
  switch(
    family,
    acquiescent = pmin(y + 1L, maxs),
    midpoint = perturb_step(y, mid, mins, maxs),
    extreme = {
      tie <- ifelse(stats::runif(length(y)) < 0.5, -1, 1)
      away <- ifelse(y == mid, mid + tie, y)
      perturb_step(y, ifelse(away < mid, mins, maxs), mins, maxs)
    }
  )
}

# A slip's replacement values. `reverse` reflects a slipped reverse-keyed item about its own
# range and leaves a forward-keyed one exactly where it was -- the no-op that makes `noise`
# the family member that works everywhere. `noise` moves one category in a drawn direction,
# and takes the interior direction at either bound rather than clamping: clamping would
# silently halve the realised rate on the floor of a floor-heavy item, which is a hidden
# interaction with the item's marginal rather than a property of the respondent.
perturb_slip_values <- function(kind, y, mins, maxs, keyed) {
  if (identical(kind, "reverse")) {
    return(ifelse(keyed, mins + maxs - y, y))
  }
  step <- ifelse(stats::runif(length(y)) < 0.5, -1L, 1L)
  step[y <= mins] <- 1L
  step[y >= maxs] <- -1L
  pmin(pmax(y + step, mins), maxs)
}

# Expand per-position slip starts into runs of `burst` consecutive PRESENTED positions, then
# scatter them back onto the columns that held those positions. At burst = 1 there is no run
# and no sequence is needed at all, which is why the default composes with any layout.
perturb_burst_mask <- function(starts, position, burst) {
  len <- ncol(starts)
  marked <- starts
  for (step in seq_len(min(burst - 1L, len - 1L))) {
    tail <- seq.int(step + 1L, len)
    marked[, tail] <- marked[, tail, drop = FALSE] |
      starts[, seq_len(len - step), drop = FALSE]
  }
  # position[i, j] is the slot column j was shown in; NA where nobody recorded it, and a
  # column whose slot nobody recorded cannot be placed inside a run.
  out <- matrix(FALSE, nrow(position), ncol(position))
  keep <- !is.na(position) & position <= len
  idx <- cbind(as.vector(row(position))[keep], as.vector(position)[keep])
  out[keep] <- marked[idx]
  out
}

# The cells one family runs on: independent per item at burst 1, and runs over the presented
# sequence above it. A response nobody gave cannot be shifted or slipped, so a missing cell is
# never selected -- which keeps the transformation from manufacturing an observation.
perturb_cells <- function(x, family, spec, rows, position) {
  applied <- matrix(FALSE, nrow(x), ncol(x), dimnames = dimnames(x))
  if (length(rows) > 0L) {
    if (identical(family, "slip") && spec$burst > 1L) {
      len <- position$length
      starts <- matrix(stats::runif(length(rows) * len) < spec$rate, length(rows), len)
      applied[rows, ] <- perturb_burst_mask(
        starts, position$position[rows, , drop = FALSE], spec$burst
      )
    } else {
      rate <- if (identical(family, "slip")) spec$rate else spec$prob
      applied[rows, ] <- matrix(stats::runif(length(rows) * ncol(x)) < rate,
                                length(rows), ncol(x))
    }
  }
  applied[is.na(x)] <- FALSE
  applied
}

# Apply one family and report what it did: which respondents carry it, the cells the
# transformation ran on, and the cells whose value actually moved. Both masks, for the same
# reason the careless masks are both kept -- a `reverse` slip on a forward-keyed item ran and
# left no trace, and the gap is the measurement of what a forward-keyed instrument costs.
perturb_one <- function(x, family, spec, mins, maxs, keyed, position, replicate) {
  rows <- perturb_draw_rows(nrow(x), spec$prevalence, replicate)
  respondent <- logical(nrow(x))
  respondent[rows] <- TRUE
  applied <- perturb_cells(x, family, spec, rows, position)
  changed <- applied
  cells <- which(applied)
  if (length(cells) > 0L) {
    item <- ((cells - 1L) %/% nrow(x)) + 1L
    y <- x[cells]
    new <- if (identical(family, "slip")) {
      perturb_slip_values(spec$kind, y, mins[item], maxs[item], keyed[item])
    } else {
      perturb_style_values(family, y, mins[item], maxs[item])
    }
    # The clean copy's storage mode is kept: widening an integer matrix to double here
    # would break the restoration identity for a reason that is not about perturbation.
    x[cells] <- if (is.integer(x)) as.integer(new) else new
    changed[cells] <- x[cells] != y
  }
  list(x = x, record = list(respondent = respondent, applied = applied,
                            changed = changed))
}

# Draw and apply every requested family, each on its own substream, and return the perturbed
# matrix beside one record per family. The families see the matrix as the previous one left
# it -- a respondent may be both acquiescent and slip-prone, and a slip on top of a shift is
# what that respondent would actually have produced -- but each family's DRAWS depend on
# nothing the others did.
perturb_apply <- function(x, spec, mins, maxs, keyed, position, seed, replicate) {
  records <- vector("list", length(spec))
  names(records) <- names(spec)
  for (family in names(spec)) {
    key <- sprintf("perturb:%s:%d", family, as.integer(replicate))
    stream <- if (is.null(seed)) NULL else derive_stream_seed(seed, key)
    before <- x
    out <- with_local_seed(stream, function() {
      perturb_one(before, family, spec[[family]], mins, maxs, keyed, position, replicate)
    })
    x <- out$x
    records[[family]] <- out$record
  }
  list(responses = x, records = records)
}
