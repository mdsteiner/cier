# The cier_contaminate() verb and the object it returns. The plan behind it is in
# R/contaminate-plan.R and the truth container in R/contaminate-truth.R.
#
# TAKES ANY CLEAN MATRIX. Generated rows and real archived rows go through identical code,
# which is what lets a simulated condition and its real-data twin be compared without also
# comparing two code paths.
#
# WHAT THE PUBLIC OBJECT HOLDS, AND WHAT IT DELIBERATELY DOES NOT. `$responses`, `$order`
# and `$items` are exactly the three inputs the scoring workflow consumes, so a contaminated
# replicate flows straight back into it with nothing re-declared. Everything else the call
# produced -- the two cell masks, the realised extents, the damage block, the clean copy
# itself -- is in the truth container and nothing on the workflow path refers to it.
#
# A CELL NOBODY ANSWERED IS NOT CONTAMINABLE BY DEFAULT. `preserve_missing = TRUE` leaves the
# gaps in the clean copy alone, even where a careless run covers them, and keeps them out
# of both cell masks: writing there changes the missingness at the same time as the
# carelessness, so no comparison can separate the two afterwards. The mechanism still writes
# over the whole span and the gaps go back after, which is what keeps an answered cell's value
# independent of where the gaps sit. R/contaminate-truth.R owns the reasoning and the realised
# denominators this decides.
#
# THE CLEAN COPY IS THE PERTURBED ONE. `perturb` applies response styles and intermittent
# inattention to CLEAN rows, before careless selection, so what the truth container calls the
# clean copy is the matrix after those transformations -- that is the baseline a detector is
# scored against, and the transformations are plausible false positives rather than
# carelessness. Their masks sit in `$truth$perturb` and enter neither cell mask.
#
# ARMS INSIDE THE CALL, REPLICATES OUTSIDE IT. `mechanism`, `extent` and `order` each take
# more than one value, and the arms then share one clean copy, one careless set, one set of
# onsets and one draw digest. Running them as N separate calls at one seed would make that
# sharing true only by a reproducibility argument that any change in draw counts silently
# breaks; running them in one call makes it structural.

# The public object: the scoring workflow's three inputs, the per-arm copies of them, and
# the truth container beside them. A one-arm call promotes that arm onto the object, so the
# common case reads flat; a crossed call leaves `$responses` and `$order` empty, because
# there is no single contaminated matrix to name.
new_cier_contamination <- function(responses, order, items, arms, truth) {
  structure(list(responses = responses, order = order, items = items, arms = arms,
                 truth = truth),
            class = "cier_contamination")
}

# The slot set IS the firewall claim, so it is checked on every object built rather than
# only in a test of one construction: `$responses`, `$order` and `$items` are exactly what
# the scoring workflow consumes, `$arms` repeats them per arm, and truth reaches the caller
# only through `$truth`. A slot added beside them is the one way a truth quantity could
# ride onto the handoff, and it fails here instead of shipping.
validate_cier_contamination <- function(x, call = rlang::caller_env()) {
  slots <- c("responses", "order", "items", "arms", "truth")
  arm_slots <- c("responses", "order", "mechanism", "extent", "layout")
  arms_ok <- length(x$arms) > 0L &&
    all(vapply(x$arms, function(arm) identical(names(arm), arm_slots), logical(1L)))
  if (!inherits(x, "cier_contamination") || !identical(names(x), slots) || !arms_ok) {
    cier_abort(
      "cier_error_input",
      c("Invalid {.cls cier_contamination} object: the slot set changed.",
        "i" = "The public half carries the responses, the administration order and the \\
               items, and nothing else. Everything else the call produced belongs \\
               in the truth container."),
      data = list(arg = "x"), call = call
    )
  }
  # A flat object names one arm; a crossed one names none, because there is no single
  # contaminated matrix. Anything else means the two shapes have come apart.
  if (is.null(x$responses) != (length(x$arms) > 1L)) {
    cier_abort(
      "cier_error_input",
      c("Invalid {.cls cier_contamination} object: the arm count and the flat slots \\
         disagree.",
        "i" = "One arm fills {.field $responses} and {.field $order}; more than one \\
               leaves both empty and carries them per arm."),
      data = list(arg = "x"), call = call
    )
  }
  invisible(x)
}

# The only door to the truth container, and it raises rather than returning nothing when
# the container is not there. A consumer that shrugged and returned NULL would let a
# sensitivity figure be computed against an empty truth set and reported as a number.
contamination_truth <- function(x, arg = "x", call = rlang::caller_env()) {
  if (!inherits(x, "cier_contamination") || !inherits(x$truth, "cier_truth")) {
    cier_abort(
      c("cier_error_no_truth", "cier_error_input"),
      c("{.arg {arg}} carries no contamination truth.",
        "i" = "Truth comes from {.fn cier_contaminate} and travels only on the object \\
               it returns. Nothing recovers it from the responses."),
      data = list(arg = arg), call = call
    )
  }
  x$truth
}

# ---- argument checking -------------------------------------------------------

# A character vector of levels over an allowlist: at least one, no duplicates, all known.
# Duplicates are refused rather than collapsed, since a repeated level is an arm asked for
# twice and the caller means one of the two spellings to be something else.
check_levels <- function(x, allowed, arg, call, label = paste(arg, "level")) {
  if (!is.character(x) || length(x) == 0L || anyNA(x)) {
    cier_abort(
      "cier_error_input",
      "{.arg {arg}} must be one or more of {.val {allowed}}.",
      data = list(arg = arg, observed = x), call = call
    )
  }
  if (anyDuplicated(x) > 0L) {
    cier_abort(
      "cier_error_input",
      "{.arg {arg}} names {.val {unique(x[duplicated(x)])}} more than once.",
      data = list(arg = arg, observed = x), call = call
    )
  }
  reject_unknown_keys(x, allowed, arg, label, call)
  x
}

# `extent` in its two readings: the labels, or the onset itself.
check_extent <- function(extent, n, call) {
  if (is.character(extent)) {
    return(list(levels = check_levels(extent, contaminate_extents(), "extent", call),
                onset = NULL))
  }
  # A number is ONE arm, and what it chooses is where the sustained run starts rather than
  # whether there is one -- so everything downstream reads the "sustained" level unchanged.
  list(levels = "sustained", onset = check_chosen_onset(extent, n, call))
}

# The onset behind a numeric `extent`: one value in (0, 1] is a touched share, n whole numbers
# are the presented positions themselves. At n = 1 the value 1 is both readings, and both
# plant the same run.
check_chosen_onset <- function(extent, n, call) {
  x <- if (is.numeric(extent)) as.numeric(extent) else NA_real_
  finite <- all(is.finite(x))
  if (all(finite, length(x) == 1L, x > 0, x <= 1)) {
    return(list(share = x))
  }
  # The upper bound is what stops an identifier column read as an onset: it passes every
  # other check, and the coercion below then turns it into NA with a bare base warning.
  if (!all(finite, length(x) == n, x >= 1, x == trunc(x), x <= .Machine$integer.max)) {
    cier_abort(
      "cier_error_input",
      c("{.arg extent} must name one or both of {.val {contaminate_extents()}}, or say \\
         where the careless run starts.",
        "x" = if (length(extent) == 0L) {
          "Got no values for {n} respondent{?s}."
        } else {
          "Got {length(extent)} value{?s} for {n} respondent{?s}, starting \\
           {.val {utils::head(extent, 3L)}}."
        },
        "i" = "One touched share in (0, 1], or one whole starting position for each row of \\
               {.arg responses}.",
        "i" = "A position counts from 1, so a column of identifiers or timestamps read as \\
               an onset is the usual cause of a refusal here."),
      data = list(arg = "extent", observed = extent), call = call
    )
  }
  list(position = as.integer(x))
}

# The caller's own mixture, in its two readings, or NULL where none was asked for. `mixture`
# says how likely each behaviour is; `assignment` says who gets which. Exactly one of them
# fills the `mixture` mechanism, because both decide the same thing and a call giving both
# would have one of them silently win.
check_mixture <- function(mixture, assignment, mechanism, n, call) {
  supplied <- names(which(c(mixture = !is.null(mixture),
                            assignment = !is.null(assignment))))
  if (!"mixture" %in% mechanism) {
    if (length(supplied) > 0L) {
      cier_abort(
        "cier_error_input",
        c("{.arg {supplied}} describe{?s/} a mixture that {.arg mechanism} never plants.",
          "i" = "Add {.val mixture} to {.arg mechanism}, or drop \\
                 {cli::qty(supplied)}{?it/them}."),
        data = list(arg = supplied[[1L]], observed = supplied), call = call
      )
    }
    return(NULL)
  }
  if (length(supplied) != 1L) {
    cier_abort(
      "cier_error_input",
      c("The {.val mixture} mechanism needs exactly one of {.arg mixture} and \\
         {.arg assignment}.",
        "i" = "{.arg mixture} names the members to draw from and how heavily to weight \\
               them; {.arg assignment} names each respondent's member directly."),
      data = list(arg = "mixture"), call = call
    )
  }
  if (!is.null(assignment)) {
    return(check_assignment(assignment, n, call))
  }
  check_mixture_members(mixture, call)
}

# The members to draw from, and one weight each. Sorted in the C locale (`method =
# "radix"`), which is what makes two spellings of one mixture one mixture: the member list
# feeds `sample.int()` and keys the substream, so leaving the caller's order alone would have
# the same members listed differently plant a different data set at one seed.
check_mixture_members <- function(mixture, call) {
  if (!is.list(mixture)) {
    cier_abort(
      "cier_error_input",
      "{.arg mixture} must be {.code list(members = , weights = )}.",
      data = list(arg = "mixture", observed = class(mixture)), call = call
    )
  }
  reject_unknown_keys(names(mixture), c("members", "weights"), "mixture",
                      "mixture field", call)
  members <- check_levels(mixture$members, contaminate_atomic_mechanisms(),
                          "mixture$members", call, "mixture member")
  if (length(members) < 2L) {
    cier_abort(
      "cier_error_input",
      c("{.arg mixture} must name two or more mechanisms.",
        "i" = "A mixture of one is that mechanism: name it in {.arg mechanism} instead."),
      data = list(arg = "mixture", observed = members), call = call
    )
  }
  check_mixture_weights(mixture$weights, length(members), call)
  weights <- mixture$weights
  ord <- order(members, method = "radix")
  members <- members[ord]
  weights <- weights[ord]
  list(id = contaminate_mixture_id(members, weights), members = members,
       weights = weights, assignment = NULL)
}

# One weight per member, or none at all. Shares rather than probabilities: only their ratio
# decides how the careless set divides, so they need not sum to anything.
check_mixture_weights <- function(weights, n_members, call) {
  if (is.null(weights)) {
    return(invisible(NULL))
  }
  ok <- checkmate::test_numeric(weights, len = n_members, lower = 0,
                                any.missing = FALSE, finite = TRUE) && sum(weights) > 0
  if (!ok) {
    cier_abort(
      "cier_error_input",
      c("{.arg mixture$weights} must be {n_members} non-negative number{?s}, not all zero.",
        "i" = "They are shares of the careless set, so {.code c(3, 1)} gives the first \\
               member three times the second's share."),
      data = list(arg = "mixture", observed = weights), call = call
    )
  }
  invisible(NULL)
}

# One mechanism named for each respondent. A per-respondent fact like an onset: length n,
# indexed by row, and read instead of drawn. Its members carry the mechanisms this call must
# be able to write, so the up-front refusals still fire before anything is planted.
check_assignment <- function(assignment, n, call) {
  # Three refusals rather than one, because a length complaint aimed at a vector of the
  # right length names the one thing about it that IS right -- which is what a factor and a
  # gap both got from a single test.
  # A matrix passes `is.character()` and can carry n cells in any shape at all, so the
  # length test alone would take a two-column table of ids down its columns and hand every
  # respondent somebody else's mechanism without a word.
  if (!is.character(assignment) || !is.null(dim(assignment))) {
    cier_abort(
      "cier_error_input",
      c("{.arg assignment} must be mechanism ids, as one flat character vector.",
        "x" = "Got {.cls {class(assignment)}}.",
        "i" = "A column read from a data frame is often a factor, which \\
               {.fn as.character} converts."),
      data = list(arg = "assignment", observed = class(assignment)), call = call
    )
  }
  if (anyNA(assignment)) {
    cier_abort(
      "cier_error_input",
      c("{.arg assignment} must name a mechanism for every respondent.",
        "x" = "{sum(is.na(assignment))} of them {?is/are} missing."),
      data = list(arg = "assignment"), call = call
    )
  }
  if (length(assignment) != n) {
    cier_abort(
      "cier_error_input",
      c("{.arg assignment} must name one mechanism for each of the {n} respondent{?s}.",
        "x" = "Got {length(assignment)} value{?s}."),
      data = list(arg = "assignment", observed = length(assignment)), call = call
    )
  }
  members <- sort(unique(assignment), method = "radix")
  reject_unknown_keys(members, contaminate_atomic_mechanisms(), "assignment",
                      "mixture member", call)
  list(id = contaminate_mixture_id(members, kind = "assignment"), members = members,
       weights = NULL, assignment = assignment)
}

# Crossed layouts must lay the same sequence out differently, not lay out different
# sequences: the onset is one presented position shared by every arm, so it has to mean the
# same thing in each.
contaminate_check_lengths <- function(orders, call) {
  lengths <- vapply(orders, function(order) as.integer(order$length), integer(1L))
  if (length(unique(lengths)) > 1L) {
    cier_abort(
      "cier_error_input",
      c("Crossed layouts must share one administered sequence length.",
        "x" = "Got {.val {lengths}}.",
        "i" = "The careless onset is one presented position, shared by every arm."),
      data = list(arg = "order", observed = lengths), call = call
    )
  }
  lengths[[1L]]
}

# ---- building an arm ---------------------------------------------------------

# One arm: apply the mechanism over the cells its extent and layout select, then record what
# it did. The mechanism draws on a substream keyed by its own id and the replicate, so the
# same mechanism draws the same variates in every arm it appears in -- common random numbers
# across layouts -- and adding or dropping a mechanism moves no other arm's draws.
# `base` is the copy every arm is BUILT from -- the perturbed one where a `perturb` spec was
# given. It is deliberately not called `clean`: the caller's own `clean` is the matrix as
# supplied, which only the damage block and the anchoring score read.
contaminate_arm <- function(row, base, it, spine, positions, orders, params, shared,
                            call) {
  k <- ncol(base)
  pos <- positions[[row$layout]]
  applied <- contaminate_applied(spine$careless, spine$onset, spine$offset,
                                 pos$position, row$extent, dimnames(base))
  # A caller-supplied mixture has no registered name to key on -- every one of them is
  # spelt `mixture` -- so it keys on its own members and weights instead.
  id <- if (identical(row$mechanism, "mixture")) shared$mixture$id else row$mechanism
  key <- sprintf("contaminate_mechanism:%s:%d", id, as.integer(shared$replicate))
  stream <- if (is.null(shared$seed)) NULL else derive_stream_seed(shared$seed, key)
  planted <- with_local_seed(stream, function() {
    contaminate_apply(base, it, applied, pos$position, row$mechanism,
                      params[[row$mechanism]] %||% list(), shared$mixture,
                      shared$donor, call)
  })
  contaminated <- planted$responses
  # The gaps go back, and out of both masks. The mechanism wrote over the whole span first,
  # so an answered cell carries the value it would carry wherever the gaps sit -- and the
  # span is what the walk is counted over, so preserving a gap cannot move the pattern the
  # respondent's other cells receive.
  if (length(shared$gaps) > 0L) {
    contaminated[shared$gaps] <- NA
    applied[shared$gaps] <- FALSE
  }
  changed <- contaminate_changed(applied, base, contaminated)
  counts <- truth_counts(applied, changed)
  e_scale <- truth_e_scale(applied, changed, shared$contaminable$scale, it$scales)
  # Per cell rather than per arm, because a mixture arm plants a different mechanism in
  # different respondents and an arm labelled "mixed" would not say which one hit whom.
  applied_by <- matrix(NA_character_, nrow(base), k, dimnames = dimnames(base))
  applied_by[applied] <- matrix(planted$mechanism, nrow(base), k)[applied]
  list(
    public = list(responses = contaminated, order = orders[[row$layout]],
                  mechanism = row$mechanism, extent = row$extent, layout = row$layout),
    truth = list(mechanism = row$mechanism, extent = row$extent, layout = row$layout,
                 order = orders[[row$layout]], applied = applied, changed = changed,
                 applied_by = applied_by,
                 e_person = truth_e_person(counts$applied, shared$contaminable$person),
                 e_person_changed = truth_e_person(counts$changed,
                                                   shared$contaminable$person),
                 e_scale = e_scale$applied, e_scale_changed = e_scale$changed,
                 e_scale_reason = e_scale$reason,
                 selected = truth_selected(applied, counts, shared$collision),
                 prevalence = truth_prevalence(counts, shared$target, nrow(base), k),
                 damage = truth_damage(shared$supplied, contaminated))
  )
}

#' Plant careless responding in a clean response matrix
#'
#' Applies a careless-responding mechanism to a share of the respondents in any clean
#' matrix -- generated rows or real archived rows -- and returns the contaminated data
#' beside a container recording exactly which cells were touched and which of them actually
#' changed. The contaminated data flows straight into the normal workflow:
#' `cier_prepare(out$responses, items, order = out$order)`.
#'
#' @details
#' **Two cell masks, and they are not the same set.** `$applied` records the cells the
#' mechanism ran on; `$changed` records the cells whose value actually moved. A replacement
#' that reproduces the response already there is careless behaviour that left no trace, and
#' no response-pattern index can see it -- so `$changed` is the set to score a detector
#' against, and `$applied` is the wider one. The gap is large on the peaked, floor-heavy
#' items common in symptom instruments: a uniform replacement leaves a selected cell
#' unchanged with probability `1/k`, a replacement drawn from the item's own marginal with
#' probability `sum(p^2)`, which can approach one in two. `$selected` reports the realised
#' counts and the realised per-item `sum(p^2)` so the gap is measured rather than assumed.
#'
#' **Raw responses, before any key reversal.** Reverse-keyed items are not reflected here
#' and the result does not depend on whether `items` declares keying at all. Contaminating
#' key-reversed data would make a straightliner's row vary across reverse-keyed items,
#' which would make straightlining both undetectable and harmless by construction.
#'
#' So an `items` frame may leave `reverse_keyed` as `NA` -- polarity not known, which is what
#' an archived instrument shipped without an authoritative key is -- and contamination runs
#' on it unchanged. Only two paths reflect an item, and each asks for the key when it is
#' taken: a scale-score `anchor`, which asks for the anchored scales' items, and a `reverse`
#' slip in `perturb`, which can land anywhere and so asks for all of them.
#'
#' **Extent and the administration order.** At `extent = "full"` every cell of a selected
#' respondent is affected, so the order is inert. Under `extent = "sustained"` an onset is
#' drawn over that respondent's presented positions **up to their last scored one**, and
#' every item from there on is affected. `onset` shapes that draw: `"uniform"` makes every
#' start equally likely, `"linear"` makes a start at position `t` exactly `t` times as
#' likely as a start at the first position. The onset stops at the last scored position
#' because an onset past it would corrupt nothing at all -- a contamination that never
#' happened rather than a careless respondent to detect -- and the planted share would
#' quietly fall below `prevalence`. Where the sequence is exactly the scored items and every
#' one was answered, a uniform onset gives a realised per-person extent uniform on
#' `1/k, ..., 1` with mean `(k + 1) / 2k`; where administered slots carry no scored column,
#' or a respondent left items blank, it is not, and `$e_person` reports what was realised.
#' A per-respondent presentation order is a permutation of the same columns, so it moves
#' which cells the run lands on -- and therefore which scales are damaged -- without changing
#' how many. An item whose position nobody recorded is never inside a run, which shortens it;
#' `$complete` says whether the order left any such gap.
#'
#' **Planting a run where you choose it.** Give `extent` a number instead of a label and the
#' onset is fixed rather than drawn. One number in `(0, 1]` is the share of the **presented
#' sequence** the run touches. It is resolved for each respondent against their own last
#' scored position, and rounded to a whole position, never below one. `extent = 0.25` makes
#' every run cover the last quarter of the sequence -- a quarter of the answered items too,
#' wherever the sequence is exactly the scored items. One whole number per respondent places
#' each run yourself, in presented position. Either way it is one `"sustained"` arm, and it
#' draws nothing. A position past a respondent's last scored one is a typed error, not a
#' silent move to a position you did not choose. `$truth$onset` reports what was planted, and
#' `$e_person` what it touched.
#'
#' **A run can only start where a scored item remains.** Many programmes administer more than
#' they export: a filler block, an attention check, an item dropped before analysis. Score the
#' exported columns alone and the last scored position is the last exported one. A run planted
#' a third of the way in then starts a third of the way through the *export*, not through what
#' the respondent sat. To get the intended support back, carry the unrecorded slots in `order`
#' as positions with no scored column. The support is then the sequence as administered, and
#' an onset that lands on one of those slots corrupts no scored cell. That is the honest
#' answer: the respondent went careless there, and the export has nothing to show for it. It
#' beats a support quietly shrunk to what was exported.
#'
#' **Missing responses stay missing.** A cell nobody answered is left alone by default, and
#' enters neither cell mask: filling it in would change the missingness at the same time as
#' the carelessness, so the two could no longer be told apart. It also manufactures
#' respondents with complete data -- on one archived battery the listwise-complete row count
#' moved from three to twenty-seven -- which breaks any comparison of the same sample before
#' and after. Set `preserve_missing = FALSE` for the wider reading, where a careless
#' respondent answers every item its run covers; `missing -> value` is a change there, as is
#' the reverse, and missing to missing never is.
#'
#' **Crossed arms.** `mechanism`, `extent` and `order` each accept more than one value, and
#' the arms then share one clean copy, one careless set, one set of onsets and one draw
#' stream, so the contrast between them carries no Monte-Carlo noise. Mechanism arms apply
#' their mechanism to exactly the same cells, so `$applied` is identical and only `$changed`
#' moves -- which measures directly how much of a mechanism's work leaves no trace. Layout
#' arms move which columns the run lands on, and therefore `$e_scale`.
#'
#' At `extent = "full"` the layout is inert for everything that depends on *which* cells were
#' affected -- `$applied`, both realised extents, the corrupted presented positions and the
#' selected-cell count all agree exactly across layout arms, which is a free check that the
#' crossing is doing what it claims. Whether the *values* agree there follows from how the
#' mechanism is defined. One defined on the item -- the random draws, `marginal`, the
#' straightlines, `midpoint`, `extreme`, `donor` -- writes a byte-identical matrix in every
#' layout arm. One that walks the presented sequence -- `alternating`, the `adjacent_*` pair,
#' `staircase`, `seesaw`, `moving_straightline`, `diagonal`, `markov` -- hands a different item
#' at each step, so each arm's row is a permutation of the same presented row. That is the
#' manipulation, not an artefact.
#'
#' **What is shared beyond one call.** A respondent's onset, and their mechanism's own
#' per-person parameter -- the category a straightliner holds, the phase an alternation starts
#' on, which behaviour a mixture gave them -- are drawn for every respondent from `seed` and
#' `replicate` alone. They therefore survive a change of `prevalence`, of `extent`, of layout
#' and of selection weighting: at one seed, anybody careless in two calls is careless in the
#' same way and from the same point in their sequence. That is what makes two calls a paired
#' contrast, and it is the only way to pair the selection weightings, which are separate calls
#' rather than arms.
#'
#' The full factorial of the three axes is not the intended use, and above `max_arms` it is
#' a typed error rather than a silent allocation: cross one axis at a time against a
#' reference level.
#'
#' **Who becomes careless.** By default anybody, drawn at random. Give `anchor` a score and
#' `link` a non-zero coefficient and carelessness relates to that score, which is what turns
#' a false positive from lost precision into a biased estimate: screening then deletes high
#' scorers under a positive link and low scorers under a negative one, moving the mean in
#' opposite directions. The draw is probability-proportional-to-size without replacement at a
#' fixed count, so `link` is a log relative selection-weight coefficient and not a logistic
#' odds ratio -- read the realised association off `$truth$selection$point_biserial` rather
#' than off `link`. Naming an `anchor` switches the draw to a weighted race, so an anchored
#' call and an unanchored one are two different draws and pick the same careless set only by
#' chance. Write the null arm of a selection contrast as `anchor = <score>, link = 0`, not
#' `anchor = NULL`: flat weights make the race a uniform sample that runs off the same
#' uniforms as the weighted arm, so the pair differs by `link` and by nothing else.
#'
#' **Never impute before screening.** Fill in missing responses and you manufacture or erase
#' the very patterns an index reads -- mean substitution writes a straight line, and a model
#' imputation writes a maximally consistent respondent. Screen first, then impute what
#' survives.
#'
#' **One call is one replicate.** Loop over `replicate` yourself, scoring and summarising
#' each replicate before discarding its matrices. `replicate` does two things, and both
#' matter to a Monte-Carlo loop. It keys every draw stream, so holding `seed` fixed and
#' advancing `replicate` gives a genuinely new draw -- new careless respondents, new onsets,
#' new values -- rather than the same one again. And it enters the careless count --
#' `floor(t*n*p) - floor((t-1)*n*p)` rather than a fixed rounding -- so realised prevalence
#' converges to `prevalence` across replicates instead of rounding the same way every time.
#' A call at a given `seed` and `replicate` reproduces bytewise, in any order, so a
#' parallelised or resumed loop cannot drift.
#'
#' @param responses Clean responses: a numeric matrix or data frame, one row per respondent,
#'   one column per item. Returned untouched in the truth container as the baseline.
#' @param items Data frame describing the battery, one row per item: `max` (largest response
#'   option, required), optionally `min` (default 1) and `scale` (needed for the per-scale
#'   realised extent). Returned untouched as `$items`.
#' @param prevalence Number in `[0, 1]` (default 0.2). Share of respondents made careless.
#' @param mechanism One or more mechanism ids -- see **Mechanisms** below. More than one
#'   crosses them.
#' @param mechanism_params Named list of per-mechanism knob lists, e.g.
#'   `list(straightline = list(anchor = "value", value = 5))`. An unknown knob name is a
#'   typed error, and a mechanism whose parameters are its definition
#'   (`staircase`, the `adjacent_*` pair, the half-ranges, the skewed straightlines) accepts
#'   none. See [cier_simulate()] for the knobs the others take.
#' @param mixture Your own mixture, for `mechanism = "mixture"`:
#'   `list(members = , weights = )`. `members` names two or more distinct mechanisms (any
#'   but the mixtures themselves), and `weights` gives each one its share of the careless
#'   set -- omitted, they are equally likely. The members are sorted before anything reads
#'   them, so listing the same mixture in a different order gives the same data set. The
#'   weights are read as written: `c(1, 2)` and `c(0.5, 1)` divide the careless set the same
#'   way but do not seed the same draw, so keep one weight vector and reuse it.
#' @param assignment The other way to fill `mechanism = "mixture"`: one mechanism id for
#'   each row of `responses`, saying who gets which rather than how likely each one is.
#'   Nothing is drawn, so a benchmark can hold every respondent's behaviour fixed while
#'   something else about the design moves. Give `mixture` or `assignment`, not both.
#' @param extent Where each careless respondent's run starts. One or both of the labels
#'   `"full"` (every cell of a selected respondent) and `"sustained"` (an onset drawn over
#'   the presented sequence, and every item from there on) -- naming both crosses them. Or,
#'   to place the run yourself, a single number in `(0, 1]`, the share of the sequence it
#'   touches, or one whole starting position per respondent in presented position. A number
#'   is one `"sustained"` arm and draws nothing.
#' @param onset How a **drawn** onset is spread over a respondent's positions. `"uniform"`
#'   (default) makes every start equally likely. `"linear"` makes a start at position `t`
#'   exactly `t` times as likely as a start at the first position, so carelessness sets in
#'   late far more often than early. Both shapes read the same variate per respondent, so two
#'   calls at one seed that differ only here are a paired contrast: the same respondents are
#'   careless, in the same way, and no start moves earlier. Naming a shape beside an `extent`
#'   that already says where the run starts is a typed error, because there is then no draw
#'   to shape.
#' @param order The administration order the careless run is planted in: `NULL` (default,
#'   the stored column order), one position per item as a vector, an `n x k` matrix or a
#'   data frame of position columns, a
#'   list spec such as `list(rule = "blocked")`, or a `cier_data` whose order is reused. To
#'   cross layouts, pass a named list of such arguments -- `list(blocked = list(rule =
#'   "blocked"), rotate = list(rule = "rotate"))`. A list carrying any of the order settings
#'   (`position`, `length`, `rule`, `per`, `blocks`, `seed`) is one order rather than a set.
#'   `"lost"` is a typed error: a run cannot be planted in a sequence you decline to name.
#' @param anchor Optional anchoring score relating carelessness to something the data
#'   measures: one finite number per respondent, or the name(s) of a scale in `items`,
#'   whose mean **keyed** response is then used. `NULL` (default) selects carelessness at
#'   random -- and a different draw from an anchored one, so the null arm of a selection
#'   contrast is `anchor = <score>, link = 0` rather than `NULL`. Taken on `responses` as
#'   supplied -- before any `perturb` transformation -- so selection cannot be contaminated
#'   by the shift it is selecting for.
#' @param link Number (default 0): how strongly carelessness relates to `anchor`. It is a
#'   **log relative selection-weight coefficient**, not a logistic odds ratio -- respondent
#'   `i` is drawn with weight proportional to `exp(link * z_i)` in a fixed-size sample, so
#'   `link = log(2)` is only approximately "a doubling of the odds of carelessness per SD",
#'   and by an amount that depends on how large a share is being made careless. What is
#'   reported rather than assumed is the realised point-biserial in
#'   `$truth$selection$point_biserial`. Positive relates carelessness to high scores,
#'   negative to low ones; both signs matter, because deleting careless respondents then
#'   moves the mean in opposite directions.
#' @param perturb Optional [cier_perturb()] spec: transformations applied to **clean**
#'   rows -- response styles and intermittent inattention. They are never counted as
#'   careless, and the clean copy the truth container carries is the perturbed matrix. The
#'   `$damage` block is taken against `responses` as you supplied it, so with a spec here it
#'   reports both layers together.
#' @param preserve_missing `TRUE` (default) leaves a cell nobody answered missing, even where
#'   the careless run covers it, and keeps it out of both cell masks. `FALSE` lets the
#'   mechanism write there, so a missing response comes back observed. The choice is inert on
#'   a matrix with no missing responses, and it can move the seeded result on one that has
#'   them -- but only in the cells that were missing: what an answered cell receives never
#'   depends on where the gaps sit. `"permute"` is the one exception under `FALSE`: it moves
#'   values that exist, so it has none to put in a gap and leaves it missing either way.
#' @param donor Optional second response matrix for `mechanism = "donor"`: the same
#'   respondents' answers on another occasion, one row per respondent **in the same row
#'   order** as `responses`, and the same number of columns. Row `i` must be the same person
#'   in both -- substituting somebody else's answers would record ordinary between-person
#'   variation as damage. Row names, where both matrices carry them, must match.
#' @param unrecorded_rows What to do with a respondent whose supplied order records fewer
#'   positions than the rest of the sample, and who therefore cannot carry a sustained run
#'   over their whole sequence: `"error"` (default) names them, `"exclude"` drops them from
#'   the eligible pool before selection so the careless count is still met exactly. Neither
#'   applies where every arm is at full extent, since the order is inert there. A column
#'   *nobody* records is a different gap -- it shortens the run for everyone equally, and
#'   shows up in the realised extent rather than being refused.
#' @param replicate Positive whole number (default 1): which replicate this call produces.
#'   It keys every draw stream, so a loop that holds `seed` fixed and advances `replicate`
#'   draws a new careless set, new onsets and new values each time. It also sets the
#'   cumulative careless count -- see *One call is one replicate*.
#' @param max_arms Positive whole number (default 16): the arm count above which a crossed
#'   call is refused.
#' @param seed Optional single whole number. Seeds the draws locally; the caller's RNG state
#'   is restored and the same seed reproduces the object bytewise.
#'
#' @return A `cier_contamination` object: `$responses` (the contaminated matrix),
#'   `$order` (the administration order it was planted in, ready for [cier_prepare()]),
#'   `$items`, `$arms` (one entry per arm, each with its own `$responses`, `$order`,
#'   `$mechanism`, `$extent` and `$layout`), and
#'   `$truth` -- a `cier_truth` container holding the clean copy (perturbed, where `perturb`
#'   was given), the careless set, the per-person onset, the `$applied` and `$changed` cell
#'   masks, the per-cell mechanism identifier, the realised per-person and per-scale extents
#'   under each mask (`$e_person` and `$e_scale` over the applied cells,
#'   `$e_person_changed` and `$e_scale_changed` over the cells that moved) with the
#'   `$contaminable` cell counts they divide by -- where the gaps are preserved, a respondent
#'   who answered nothing at all, or nothing on one scale, has no extent there and reports
#'   `NA` --
#'   the realised prevalences and selection counts, `$selection` (how the careless set was
#'   drawn, with the realised point-biserial where an `anchor` was named), `$perturb` (one
#'   record per clean-row transformation family, or `NULL`), the draw digest, and a
#'   descriptive `$damage` block -- how far the item means, the item SDs and the item pair
#'   correlations moved, measured against `responses` **as you supplied it**, so it reports
#'   what the whole call did rather than the contamination alone. Where a `perturb` spec was
#'   given, it therefore covers both layers; run the same call without one to read the
#'   contamination on its own, against a bit-identical careless set and the same planted
#'   cells. `"marginal"` and `"permute"` draw from the clean copy, which is the perturbed one,
#'   so those two -- and any `mixture` holding either -- write different values in the two
#'   runs, and the pair is not exact there. On a crossed call `$responses` and `$order` are
#'   `NULL` and the arms carry them.
#'
#'   **The truth container is not an input to anything that scores.** Hand
#'   `$responses`, `$items` and `$order` onward; keep the container to score the answers
#'   against.
#'
#' @section Mechanisms:
#' Nineteen named mechanisms, each a fixed way of answering without reading. Most write a
#' value; `permute` and `donor` move one that is already there, and the three mixtures write
#' whatever the member a respondent drew would have written.
#'
#' | `mechanism` | what a careless cell becomes |
#' |---|---|
#' | `"random"` | a category drawn uniformly from that item's options |
#' | `"marginal"` | drawn with replacement from that item's distribution in the clean data |
#' | `"permute"` | one of the careless answers to that same item, shuffled among them |
#' | `"random_upper"` / `"random_lower"` | uniform over that item's upper / lower half |
#' | `"straightline_uniform"` | one category, the same in every item, drawn uniformly |
#' | `"straightline_low"` / `"straightline_high"` | as above, tilted low / high |
#' | `"alternating"` | the two endpoints in alternation |
#' | `"adjacent_low"` | two neighbouring categories in alternation, at the bottom |
#' | `"adjacent_mid"` | two neighbouring categories in alternation, straddling the middle |
#' | `"adjacent_high"` | two neighbouring categories in alternation, at the top |
#' | `"staircase"` | a step-of-one walk up the categories and back down, from the first |
#' | `"seesaw"` | the same walk, turning between two categories drawn for that person |
#' | `"moving_straightline"` | the same walk, holding each category for 2 to 10 items |
#' | `"mixed"` | one of uniform random, uniform straightline or staircase, drawn per person |
#' | `"mixed_family"` | one of thirteen variants per person, the four behaviours equally likely |
#' | `"mixture"` | one of the members you name in `mixture`, or the one `assignment` gives them |
#' | `"donor"` | that respondent's own value in `donor` |
#'
#' `"straightline"`, `"midpoint"`, `"extreme"`, `"diagonal"` and `"markov"` are the same
#' machinery with its knobs exposed -- `"staircase"` is `"diagonal"` at `step = 1` from
#' category 1 with `bounce = TRUE`.
#'
#' **`"straightline"` and `"straightline_uniform"` do not hold the same category, and the
#' difference is not a rounding detail.** Bare `"straightline"` draws the repeated category
#' as a *continuous* position on the scale and discretises it afterwards, which gives each of
#' the two **extreme** categories half the weight of an interior one -- the two ends each
#' catch half a category's worth of the position range. `"straightline_uniform"` draws the
#' category itself, so every category is equally likely. Since endpoint straightlining is the
#' pattern most indices are tuned to, the choice moves how hard the data is to screen: take
#' `"straightline_uniform"` unless you specifically want the interior tilt. It is also why the
#' registered mixtures and the behaviour families hold the grid-drawn variants and not this one.
#'
#' **A pattern that never fails is easier to catch than any real one.** A perfectly regular
#' sequence is separable by anything that reads transitions, so the mechanisms that write one
#' take `break_prob`: each written cell is replaced by a uniform draw on that item's own
#' options with that probability, leaving the pattern recognisable but no longer exact. It is
#' available on `"straightline"`, `"alternating"`, `"midpoint"`, `"extreme"`, `"diagonal"` and
#' `"markov"` -- the ones that write a sequence, so not on the random draws, `"marginal"` or
#' `"donor"`, which already write values a break could not change -- and defaults to 0. To
#' break a registered
#' variant, call the producer it wraps with its own parameters: `"staircase"` with a break is
#' `mechanism = "diagonal"`, `mechanism_params = list(diagonal = list(step = 1, start = 1,`
#' `bounce = TRUE, break_prob = 0.2))`.
#'
#' **Every definition holds at both parities of `k`, and per item.** A questionnaire may mix
#' 4- and 7-option items in one sequence, so "the endpoints", "the middle pair" and "the
#' upper half" are computed from each item's own `min` and `max`: the halves exclude the
#' central category at odd `k` and split evenly at even `k`, and the middle pair is
#' `{k/2, k/2 + 1}` at even `k` and the exact midpoint with the category above it at odd `k`.
#' `"markov"` is the exception and says so: one transition matrix is one chain, so it refuses
#' a battery whose items differ in response width.
#'
#' **Most mechanisms are some index's blind spot, and that is what they are for.** Whether
#' the patterns an index detects are the patterns that damage an estimate cannot be answered
#' with one mechanism, and it is the reason to combine indices rather than pick one.
#'
#' - **Adjacent alternation** gives a within-person SD *below* an ordinary respondent's, so it
#'   sits in IRV's lower tail while endpoint alternation sits in the upper -- and its longest
#'   run is one response, invisible to an upper-tail LongString.
#' - **The staircase** has ordinary within-person SD, ordinary run lengths and no repeated
#'   value, so IRV and LongString are both blind to it while a transition-predictability index
#'   sees it plainly. **The seesaw** is the same walk over part of the scale, which lowers the
#'   within-person SD without ever repeating a value either. **The moving straightline** is
#'   the one walk that does repeat: it holds each category for several items, so it is the
#'   only member of the family LongString can see.
#' - **Item-marginal random** leaves every item mean and SD intact **in expectation** and
#'   destroys only the relationships between items, so nothing reading marginals can see it
#'   -- and the sequence family cannot see random responding of any flavour. In expectation is
#'   not exactly: the draw is **with replacement**, so a realised item mean does move -- by
#'   more the wider that item's spread and the higher the prevalence, and by less the larger
#'   the sample. **The within-item permutation** is the exact form of the same idea: it
#'   shuffles the careless respondents' own clean answers inside each item instead of drawing
#'   from that item's distribution, so the item's realised distribution does not move at all
#'   rather than only on average. Use it where an
#'   estimate is being compared against a fixed set of item marginals; use `"marginal"` where
#'   the careless rows have to be independent of one another. It needs two careless
#'   respondents to move anything, because one can only take their own answers back. It
#'   permutes the answers inside an item and not the sequence --
#'   `order = list(rule = "permute")` is the other one.
#' - **The half-ranges** are a realism level rather than a blind spot: real careless responding
#'   is often confined to one end of the scale.
#' - **The two mixtures** exist because one mechanism per data set makes every data set
#'   internally homogeneous, which is where a rule combining several indices has least to
#'   offer. `"mixed"` gives each of its three members one third of the careless set.
#'   `"mixed_family"` reaches all thirteen variants and weights them by *behaviour*: it draws
#'   one of the four families -- random, straightline, alternating, staircase -- with equal
#'   probability, then one of that family's variants uniformly. The staircase family holds the
#'   three walks. That gives 1/12 to each of the three random, three straightline and three
#'   walk variants and 1/16 to each of the four alternating
#'   ones. Weighting the thirteen ids equally instead would hand a behaviour a share
#'   that follows how many variants it happens to have. `$truth$applied_by` names the variant
#'   each careless respondent got either way, so the realised shares are always reportable.
#' - **Your own mixture** is `mechanism = "mixture"` with either `mixture` (the members and
#'   their shares, drawn per person) or `assignment` (one member named for each respondent,
#'   drawn not at all) -- see the examples. Anything but a mixture can be a member, `donor`
#'   and the knob-bearing producers included, and a member takes its own defaults, since a
#'   mixture accepts no knobs.
#'
#' @seealso [cier_simulate()] to generate a clean matrix first, [cier_prepare()] and
#'   [cier_score()] for the workflow the result feeds.
#' @export
#' @examples
#' items <- data.frame(scale = rep(c("E", "A", "C"), each = 4L), max = 5)
#' clean <- matrix(sample.int(5L, 60L * 12L, replace = TRUE), 60L, 12L)
#'
#' out <- cier_contaminate(clean, items, prevalence = 0.2,
#'                         mechanism = "straightline", extent = "sustained", seed = 1)
#' out
#'
#' # The contaminated data flows straight into the workflow. The order travels with the
#' # responses, because the planted run is contiguous in the sequence, not in the columns.
#' scores <- cier_score(out$responses, out$items, order = out$order)
#'
#' # Score the answers against the cells that actually changed.
#' truth <- out$truth
#' careless <- rowSums(truth$changed) > 0L
#' tapply(scores$value[, "cier_longstring"], careless, median)
#'
#' # Plant every run over the last third of the sequence, with nothing drawn.
#' fixed <- cier_contaminate(clean, items, prevalence = 0.2, mechanism = "straightline",
#'                           extent = 1 / 3, seed = 1)
#' range(fixed$truth$onset, na.rm = TRUE)
#'
#' # Your own mixture: four straightliners for every random responder.
#' own <- cier_contaminate(clean, items, prevalence = 0.5, mechanism = "mixture",
#'                         mixture = list(members = c("straightline_uniform", "random"),
#'                                        weights = c(0.8, 0.2)), seed = 1)
#' table(own$truth$applied_by[, 1L])
cier_contaminate <- function(responses, items, prevalence = 0.2,
                             mechanism = "random", extent = "full",
                             onset = contaminate_onset_shapes(),
                             mechanism_params = list(), mixture = NULL,
                             assignment = NULL, order = NULL, donor = NULL,
                             anchor = NULL, link = 0, perturb = NULL,
                             preserve_missing = TRUE,
                             unrecorded_rows = c("error", "exclude"),
                             replicate = 1L, max_arms = contaminate_max_arms(),
                             seed = NULL) {
  call <- rlang::current_env()
  clean <- check_responses(responses, call = call)
  n <- nrow(clean)
  k <- ncol(clean)
  it <- check_items_contaminate(items, k, call = call)
  check_number(prevalence, "prevalence", lower = 0, upper = 1, call = call)
  mechanism <- check_levels(mechanism, contaminate_mechanisms(), "mechanism", call)
  extent_spec <- check_extent(extent, n, call)
  extent <- extent_spec$levels
  chosen <- extent_spec$onset
  shape <- check_choice(onset[1L], "onset", contaminate_onset_shapes(), call)
  # `onset` shapes a DRAW. An `extent` that names the onset makes none, so a shape named
  # beside one asks for a distribution nothing ever samples.
  if (!is.null(chosen) && !missing(onset)) {
    cier_abort(
      "cier_error_input",
      c("{.arg onset} shapes a drawn onset, but {.arg extent} already says where the run \\
         starts.",
        "i" = "Drop {.arg onset}, or give {.arg extent} a label."),
      data = list(arg = "onset", observed = onset), call = call
    )
  }
  sim_check_pattern_params(mechanism_params, mechanism, "mechanism_params",
                           contaminate_knob_names(), call = call)
  mixture <- check_mixture(mixture, assignment, mechanism, n, call)
  producers <- contaminate_producers(mechanism, mixture$members)
  sim_check_lattice(producers, it$min, it$max, "mechanism", call)
  donor <- check_donor(donor, clean, producers, call)
  check_flag(preserve_missing, "preserve_missing", call = call)
  unrecorded_rows <- check_choice(unrecorded_rows[1L], "unrecorded_rows",
                                  c("error", "exclude"), call)
  check_count(replicate, "replicate", call = call)
  check_count(max_arms, "max_arms", call = call)
  if (!is.null(seed)) {
    check_int(seed, "seed", call = call)
  }
  perturb <- check_perturb(perturb, call = call)
  check_number(link, "link", call = call)
  specs <- contaminate_order_arms(order)
  labels <- contaminate_order_labels(specs, items)
  check_unique_names(labels, "order", call = call)
  perturb_check_layouts(perturb, length(labels), call)
  grid <- contaminate_grid(mechanism, extent, labels)
  contaminate_check_arms(grid, n, k, max_arms, call)
  target <- contaminate_target_count(n, prevalence, replicate)
  # The base stream is keyed by the replicate, so the spine -- who is careless and where
  # their run starts -- moves between replicates like every substream already did.
  built <- with_local_seed(replicate_stream_seed(seed, replicate), function() {
    orders <- contaminate_orders(specs, labels, items, clean, seed, replicate, call)
    len <- contaminate_check_lengths(orders, call)
    pool <- contaminate_pool(orders, extent, unrecorded_rows, n, call)
    positions <- lapply(orders, contaminate_positions, n = n, k = k)
    # The clean copy every arm is built from is the PERTURBED one: a response style and a
    # slip are things a careful respondent did, so they belong to the baseline a detector is
    # scored against rather than to the contamination. The anchoring score is taken on the
    # copy as supplied, so selection cannot be contaminated by the shift it selects for.
    perturbed <- contaminate_perturb(clean, perturb, it, positions, seed, replicate,
                                     call)
    base <- perturbed$responses
    z <- contaminate_anchor(anchor, clean, it, n, link, call)
    spine <- contaminate_spine(n, pool, target, contaminate_t_max(positions, n), len,
                               z, link, chosen, shape, seed, replicate, call)
    # Everything an arm needs that does not vary between arms -- the item means and SDs, the
    # item pair correlations, the marginal collision probabilities, which cells carry a
    # response -- taken once here rather than once per arm. The moments and the collision
    # probabilities come off DIFFERENT matrices: the damage block asks what the call did to
    # the data the caller handed in, so it compares against that matrix, while the collision
    # probabilities describe the distribution a replacement was drawn from, which is the
    # perturbed copy the arms are built from.
    observed <- if (preserve_missing && anyNA(base)) !is.na(base)
    shared <- list(target = target,
                   supplied = truth_moments(clean), collision = truth_collision(base),
                   replicate = replicate, seed = seed, donor = donor,
                   mixture = mixture,
                   substituted = "donor" %in% producers,
                   # The cells to put back after each arm has planted, as positions rather
                   # than a second mask: an arm then restores them and clears them from its
                   # applied mask in place, instead of building two more n x k logicals.
                   gaps = if (is.null(observed)) integer(0L) else which(!observed),
                   preserve_missing = preserve_missing,
                   contaminable = contaminate_contaminable(base, observed, it$scales))
    arms <- lapply(seq_len(nrow(grid)), function(i) {
      contaminate_arm(grid[i, ], base, it, spine, positions, orders, mechanism_params,
                      shared, call)
    })
    names(arms) <- grid$arm
    list(spine = spine, positions = positions, arms = arms, len = len, clean = base,
         shared = shared,
         selection = list(rule = if (is.null(z)) "uniform" else "score", target = target,
                          realised = length(spine$rows), anchor = z, link = link,
                          point_biserial = contaminate_point_biserial(z, spine$careless)),
         perturb = perturbed$records)
  })
  contamination_assemble(built$clean, it, items, grid, built, built$shared, call)
}

# Run the clean-row transformations, or record that none were asked for. Each family draws on
# its own substream, so a call with no `perturb` and a call with one share a bit-identical
# careless set, onset set and draw digest at the same seed -- which is what makes an
# unperturbed run and a perturbed one a paired contrast rather than two runs at one seed.
contaminate_perturb <- function(clean, perturb, it, positions, seed, replicate,
                                call = rlang::caller_env()) {
  if (is.null(perturb)) {
    return(list(responses = clean, records = NULL))
  }
  # A `reverse` slip reflects the item it lands on, and a slip can land anywhere, so this
  # one family needs the whole key. Every other family is defined on the raw categories and
  # runs on an instrument whose polarity nobody exported.
  if (perturb_reflects_items(perturb)) {
    assert_keying_declared(
      it$reverse_keyed, "A `reverse` slip",
      "Declare those items' polarity, or use {.code kind = \"noise\"}, which moves one
       category in a drawn direction and reads no keying.",
      call = call
    )
  }
  perturb_apply(clean, perturb, it$min, it$max, it$reverse_keyed, positions[[1L]],
                seed, replicate)
}

# The second matrix a same-person substitution draws from, and the row-alignment contract
# that makes it truth rather than noise. Row i must be the same respondent in both matrices:
# the API carries no respondent identifier, so row position is the only identity there is,
# and substituting someone else's answers would record ordinary between-person variation as
# damage. Where both matrices DO carry row names they are an identifier, and they must match
# exactly -- a declaration the caller can be held to instead of one they merely made.
check_donor <- function(donor, clean, producers, call) {
  if (is.null(donor)) {
    if ("donor" %in% producers) {
      cier_abort(
        c("cier_error_donor", "cier_error_input"),
        c("Same-person substitution needs {.arg donor}.",
          "i" = "Pass the same respondents' responses from another occasion, one row per \\
                 respondent in the same order as {.arg responses}."),
        data = list(arg = "donor"), call = call
      )
    }
    return(NULL)
  }
  donor <- check_responses(donor, arg = "donor", call = call)
  ids <- rownames(donor)
  aligned <- identical(dim(donor), dim(clean)) &&
    (is.null(ids) || is.null(rownames(clean)) || identical(ids, rownames(clean)))
  if (!aligned) {
    cier_abort(
      c("cier_error_donor", "cier_error_input"),
      c("{.arg donor} must carry the same respondents as {.arg responses}, in the same \\
         row order.",
        "x" = "It is {nrow(donor)} x {ncol(donor)} against {nrow(clean)} x {ncol(clean)}, \\
               and any row names it carries must match.",
        "i" = "Row i is the same person in both, or the changed cells record ordinary \\
               between-person variation as damage."),
      data = list(arg = "donor"), call = call
    )
  }
  # Response categories are whole numbers, so a donor stored as doubles matches the mode it
  # is substituted into. Otherwise the contaminated matrix widens to double and restoring
  # the changed cells no longer reproduces an integer clean copy exactly.
  if (identical(storage.mode(clean), "integer") && is_finite_whole(donor[!is.na(donor)])) {
    storage.mode(donor) <- "integer"
  }
  donor
}

# Put the two halves together: the public arms, and the truth container the spine and the
# per-arm truth records go into.
contamination_assemble <- function(clean, it, items, grid, built, shared, call) {
  spine <- built$spine
  arms <- lapply(built$arms, `[[`, "public")
  truth_arms <- lapply(built$arms, `[[`, "truth")
  complete <- all(vapply(built$positions, `[[`, logical(1L), "complete"))
  truth <- new_cier_truth(
    list(clean = clean, careless = spine$careless, onset = spine$onset,
         offset = spine$offset, length = built$len, complete = complete,
         preserve_missing = shared$preserve_missing,
         contaminable = shared$contaminable,
         selection = built$selection, perturb = built$perturb,
         # `donor` where a mechanism substituted somebody's own answers from a second
         # matrix, `self` where every planted value was written from nothing.
         rows = list(n = nrow(clean),
                     source = if (isTRUE(shared$substituted)) "donor" else "self",
                     aligned = TRUE),
         scales = it$scales,
         digest = contaminate_digest(spine, built$len, shared$replicate),
         replicate = as.integer(shared$replicate), seed = shared$seed, grid = grid),
    truth_arms
  )
  validate_cier_truth(truth, call = call)
  single <- length(arms) == 1L
  out <- new_cier_contamination(
    responses = if (single) arms[[1L]]$responses,
    order = if (single) arms[[1L]]$order,
    items = items, arms = arms, truth = truth
  )
  validate_cier_contamination(out, call = call)
  out
}

# ---- printing ----------------------------------------------------------------

#' Print a contaminated data set
#'
#' Summarizes what [cier_contaminate()] returned: the arms, the planted share, and where
#' the truth container sits.
#'
#' @param x A `cier_contamination` object from [cier_contaminate()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_contamination <- function(x, ...) {
  truth <- contamination_truth(x)
  n <- length(truth$careless)
  k <- ncol(truth$clean)
  n_careless <- sum(truth$careless)
  pct <- sprintf("%.1f", round(100 * n_careless / n, 1))
  grid <- truth$grid
  n_arms <- nrow(grid)
  shape <- if (is.null(x$responses)) {
    "$arms carries one $responses and $order per arm."
  } else {
    "$responses and $order feed cier_prepare() directly."
  }
  lines <- cli::cli_format_method({
    cli::cli_rule(left = "cier_contaminate")
    cli::cli_text("Respondents: {n} x {k} items -- {n_careless} made careless \\
                   ({pct}%), replicate {truth$replicate}.")
    cli::cli_text("Mechanisms: {.val {unique(grid$mechanism)}}; \\
                   extent: {.val {unique(grid$extent)}}; \\
                   layouts: {.val {unique(grid$layout)}}.")
    cli::cli_text("Arms: {n_arms}. {shape}")
    cli::cli_text("Truth: $truth -- the clean copy, the cell masks, the realised \\
                   extents and the damage block.")
    cli::cli_text("Simulated carelessness is more stylized than the real thing; anchor \\
                   accuracy claims to labelled data.")
  })
  cat(lines, sep = "\n")
  cat("\n")
  invisible(x)
}
