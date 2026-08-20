# Public cier_simulate() orchestrator: wires the kernels (sim-attentive.R or sim-efa.R,
# sim-plan.R, sim-patterns.R, sim-times.R, sim-direct.R, perturb.R) into a validated
# cier_sim. No statistical logic here. The order attentive -> plan -> content -> times ->
# checks is load-bearing: reordering reorders every seeded draw.
#
# THREE THINGS RUN OFF THEIR OWN SUBSTREAM AND TAKE NOTHING FROM THE MAIN ONE: the
# administration order, each clean-row transformation family, and the EFAtools generator.
# That is why the layer can be added at all -- at the default arguments none of them draws,
# and with them the careless plan, the times and the checks are bit-identical to a call
# without them. It is the same rule the per-index score streams keep, for the same reason:
# off one sequential stream, WHICH OPTIONAL PIECES WERE REQUESTED would decide who is
# careless.
#
# THIS IS NOT A WRAPPER AROUND cier_contaminate(), AND MAKING IT ONE WOULD BREAK A FROZEN
# CONTRACT. Routing generation-then-contamination through that verb reorders this one's draws:
# its pattern, extent and span draws are differently constructed, its extent vocabulary is
# full/sustained against full/partial/temporary here, and its mechanism values come off
# per-mechanism substreams. This function's draw order is frozen and a digest test asserts it.
# What the two DO share is the kernels -- the balanced careless count, the two selection rules
# and the presented-position walk all live in R/contaminate-plan.R and are called from here --
# so how carelessness is allocated cannot change in one verb and not the other.

# Equal weight on every pattern, per Welz & Alfons (2023). No study estimates a real-world
# mixture, so unequal weighting would be invented.
sim_default_patterns <- function() {
  stats::setNames(rep(1 / 8, 8L), sim_pattern_names())
}

# Validate a per-pattern knob list: a named list whose names subset `allowed`, each entry a
# list. Catches typos that would otherwise plant nothing silently. Shared with
# cier_contaminate(), whose mechanisms take the same producers under `mechanism_params` -- so
# `arg` names whichever the caller wrote and `knobs` is that caller's knob table, which is
# not the same table: a registered mechanism accepts none.
sim_check_pattern_params <- function(pattern_params, allowed, arg = "pattern_params",
                                     knobs = sim_pattern_knob_names(),
                                     call = rlang::caller_env()) {
  if (!is.list(pattern_params)) {
    cier_abort("cier_error_input",
               "{.arg {arg}} must be a list.",
               data = list(arg = arg), call = call)
  }
  if (length(pattern_params) == 0L) {
    return(invisible(NULL))
  }
  nms <- names(pattern_params)
  check_unique_names(nms, arg, call)
  reject_unknown_keys(nms, allowed, arg, paste(arg, "name"), call)
  for (nm in nms) {
    given <- pattern_params[[nm]]
    if (!is.list(given)) {
      cier_abort(
        "cier_error_input",
        "{.arg {arg}${nm}} must be a named list of knobs.",
        data = list(arg = arg, observed = nm), call = call
      )
    }
    if (length(given) > 0L) {
      check_unique_names(names(given), paste0(arg, "$", nm), call)
      reject_unknown_keys(names(given), knobs[[nm]], paste0(arg, "$", nm), "knob", call)
    }
  }
  invisible(NULL)
}

# Validate the numeric scalar knobs BEFORE the first RNG draw so a bad value aborts before
# any draws. Pure (no RNG), so hoisting leaves the stream unchanged. Redundant with the
# inner kernels' own copies (kept for direct callers). n_checks allows the default 0.
#
# SPLIT IN TWO BECAUSE ONE HALF NEEDS THE SEQUENCE LENGTH AND THE OTHER DOES NOT. The onset
# window is bounded by the administered sequence, and resolving that sequence can itself draw
# -- a generated layout on an unseeded call. So everything judgeable without it is judged
# first, which keeps "a bad argument aborts before any draw" true of every argument whose
# validity the sequence does not define.
sim_validate_scalars <- function(prop_partial, prop_temporary, onset_window, p,
                                 n_checks, p_fail_careless, p_fail_attentive,
                                 call) {
  sim_validate_shares(prop_partial, prop_temporary, n_checks, p_fail_careless,
                      p_fail_attentive, call)
  sim_validate_window(prop_temporary, onset_window, p, call)
}

# The knobs that mean the same thing whatever the administered sequence turns out to be.
sim_validate_shares <- function(prop_partial, prop_temporary, n_checks, p_fail_careless,
                                p_fail_attentive, call) {
  check_number(prop_partial, "prop_partial", lower = 0, upper = 1, call = call)
  check_number(prop_temporary, "prop_temporary", lower = 0, upper = 1,
               call = call)
  if (prop_partial + prop_temporary > 1 + 1e-8) {
    cier_abort("cier_error_input",
               "{.arg prop_partial} + {.arg prop_temporary} must not exceed 1.",
               data = list(arg = "prop_partial"), call = call)
  }
  check_count_nonneg(n_checks, "n_checks", call = call)
  check_number(p_fail_careless, "p_fail_careless", lower = 0, upper = 1,
               call = call)
  check_number(p_fail_attentive, "p_fail_attentive", lower = 0, upper = 1,
               call = call)
  invisible(NULL)
}

# The onset window, which only means anything against a sequence length.
sim_validate_window <- function(prop_temporary, onset_window, p, call) {
  win <- sim_resolve_onset_window(onset_window, p, call)
  if (prop_temporary > 0 && (p < 3L || win[[1L]] > p - 2L)) {
    cier_abort(
      "cier_error_input",
      c("Temporary carelessness needs at least 3 items and an onset window that \\
         leaves a recovery column.",
        "x" = "Got p = {p}, onset window [{win[[1L]]}, {win[[2L]]}]."),
      data = list(arg = "prop_temporary"), call = call
    )
  }
  invisible(NULL)
}

#' Simulate survey responses with planted careless responding
#'
#' Generates a survey dataset -- raw responses, response times, and optional
#' attention checks -- in which a known share of respondents answer carelessly
#' with a known pattern, extent, and onset. Attentive responses come from a
#' graded response model over the scales in `items`; careless rows are overwritten
#' on their planted span and answer faster there. The returned object feeds
#' [cier_score()] directly, and **`order = x$order` belongs in that call whenever you asked
#' for an administration order**:
#' `cier_score(x$responses, x$items, order = x$order, seconds = x$seconds,
#' page_seconds = x$page_seconds, items_per_page = x$items_per_page)`, scored against
#' `x$truth`. Dropping `order` there is silent and wrong rather than merely incomplete: the
#' onset was planted over the sequence the respondents saw, so without it
#' [cier_longstring], [cier_lazr] and [cier_autocorrelation] look for those runs in the
#' stored column order and find runs nobody experienced. The attention checks in
#' `x$checks` are yours to score with your own rule -- most instruments carry several and
#' combine them their own way, which no single index can express.
#'
#' @details
#' **Scope.** For power analysis, study design, method comparison on planted patterns,
#' recovery / property tests, and replicating published designs. Not evidence of real-world
#' validity: simulated carelessness is more stylized than real, and a simulation-trained
#' advantage may not transfer (Schroeders et al. 2022). Anchor accuracy claims to labeled
#' real data.
#'
#' **Generators.** `generator = "grm"` (default) uses the package's own graded response
#' model, described below, and needs nothing installed. It is an *exact-population*
#' generator: the correlation structure it draws from is exactly the one its parameters
#' imply, with no residual structure beyond sampling error. `generator = "efa"` routes to
#' `EFAtools::efa_simulate()`, which adds a controlled amount of model error
#' (`model_error = "CB"` to `target_rmsea = 0.05` by default) and returns the population
#' correlation matrix in `attr(x, "generator")$population` -- what you need if an outcome is
#' defined against a true population parameter rather than a sample estimate. It takes
#' `loadings`, `factor_cor` and `marginals` (as per-item category proportions) and refuses
#' `thresholds`, `trait_distribution` and `trait_params`, which it does not read. EFAtools is
#' a suggested package: install it, or stay on `"grm"`.
#'
#' **The latent traits come back, so you can ask what screening cost the estimate.**
#' `attr(x, "generator")$traits` is an n x factors matrix -- one row per respondent in the
#' order `$responses` carries them, one column per column of `loadings`. The column names come
#' from that matrix: the default gives one factor per scale and names each column after its
#' scale, so `traits[, "E"]` finds that scale's trait. A `loadings` matrix you supply keeps
#' your own column names -- or `factor_cor`'s, if only that one is named -- and carries none
#' if you named neither, in which case index it by position: a name the package invented
#' would not be one you could trust.
#' Careless respondents have a trait like anybody else: it is what they would have
#' answered from, so the correlation between it and a scale score taken on their overwritten
#' row is exactly the question a screening study asks. Compare that correlation before and
#' after dropping the flagged rows and you have measured what the screen recovered, against
#' truth rather than against a second estimate.
#' `generator = "efa"` cannot answer it -- `EFAtools::efa_simulate()` returns the data and
#' the population matrix but not the factor scores it drew -- so there the field is `NULL`
#' and `$traits_reason` says why. It is on the attribute and not a slot on purpose: the slot
#' set is the validated contract the scoring workflow reads, and a true trait is generator
#' record rather than data to score.
#'
#' **A factor correlation is not a scale-score correlation, and the gap is not a constant.**
#' `factor_cor` sets the correlation between the *latent factors*. What you observe between
#' two scale scores is attenuated by categorising the responses and by finite scale
#' reliability -- so it depends on how long the scales are and how strongly the items load,
#' not on `factor_cor` alone. Setting `factor_cor` to the correlation you want to observe
#' will miss it, and by a different amount in every design: at `factor_cor = .35` and
#' five-option items the observed scale-score correlation ran from .19 (4 items per scale,
#' loadings .5) to .33 (20 items, loadings .7). If you are targeting an observed
#' correlation, solve for `factor_cor` by simulating your own design rather than setting it
#' to the number you want.
#'
#' **Never impute before screening.** Filling in missing responses manufactures or erases
#' the very patterns an index reads -- mean substitution writes a straight line, and a model
#' imputation writes a maximally consistent respondent. Screen first, then impute what
#' survives.
#'
#' **Attentive model.** A graded response model: one factor per scale in `items`, default
#' loadings 0.7, identity factor correlations, latent traits from `trait_distribution`.
#' Reverse-keyed items load negatively, so the matrix is raw (as-clicked) and keying-sensitive
#' indices reverse-score internally from `items`. Thresholds come from `marginals` (presets or
#' probability vectors; default `"peaked"`, an as-clicked target) or raw `thresholds`
#' (mutually exclusive). Default loadings can leave synonym / antonym pairs below
#' [cier_psychsyn] / [cier_psychant]'s `critical_r`; raise `loadings` toward 0.8 or lower
#' `critical_r`.
#'
#' **Thresholds cut the raw response, so a shift meant to move a keyed score must be signed.**
#' Reverse-keyed loadings are negated *before* the categories are cut, so a threshold is a
#' cut-point on what the respondent clicked. Lowering a reverse-keyed item's thresholds
#' therefore raises its raw response and *lowers* its keyed one: an unsigned shift on every
#' item moves the two keying halves in opposite directions. On a scale with balanced keying
#' the keyed **mean** then does not move at all -- measured on 24 items with 12 reverse, a
#' flat `+0.30` moved the raw item mean by `-0.33` and the keyed mean by nothing -- though
#' a third of the cells changed and the keyed item means split by `+/-0.33`. Sign the shift by
#' `reverse_keyed` to move the keyed distribution (same design: keyed `-0.33`, raw
#' unmoved). Where the keying is *not* balanced inside the scale you are averaging, or the
#' two halves differ in thresholds or in number of categories, the cancellation is partial and
#' an unsigned shift moves the keyed mean by an amount you did not choose.
#'
#' **Declaring `reverse_keyed` regenerates; it does not re-encode.** Negating a loading negates
#' the item's signal but not its residual, so a reverse-keyed item's responses are not
#' `max + min - x` of the forward ones. Two calls at one seed differing only in the keying
#' column are byte-identical on the forward items and effectively independent on the reverse
#' ones. To hold everything but the keying fixed, generate all-forward at `prevalence = 0` and
#' re-encode each reverse item yourself as `min + max - x`. That reproduces this model only
#' under a symmetric `marginals` preset (`"uniform"`, `"peaked"`, `"bimodal"`), because the
#' thresholds ignore keying. Never re-encode a *contaminated* matrix: the planted careless
#' block is keying-blind, and reflecting it destroys the raw pattern an index reads.
#'
#' **Patterns.** `patterns` weights the eight styles: `random`, `straightline`, `midpoint`,
#' `extreme`, `diagonal` (with a bounce option), `alternating`, `markov`, and `speeder`
#' (attentive content but careless times); the default weights all equally. Per-style knobs
#' go in `pattern_params`, a named list of named knob lists (e.g.
#' `list(straightline = list(anchor = "value", value = 5))`). An unknown knob name is a typed
#' error; what is applied is recorded in `truth$params`. Accepted knobs:
#'
#' - `speeder`: none.
#' - `random`: `range` (`"full"`, `"upper"` or `"lower"` -- the item's own half, excluding
#'   the central category where it has one).
#' - `straightline`: `anchor` (`"position"` or `"value"`, default `"position"`),
#'   `q` (relative position 0..1), `value` (a whole number in every item's
#'   range), `switch_prob` (0..1, default 0), `c_dist` (`"uniform"`, `"low"` or `"high"` --
#'   draws the repeated category from the category grid instead of continuously, so it
#'   cannot be combined with `q` or with the value anchor). Left unset, the repeated category
#'   comes from a **continuous** position that is discretised afterwards, which gives each of
#'   the two extreme categories half the weight of an interior one; `c_dist = "uniform"` is
#'   the flat draw. Endpoint straightlining is what most indices are tuned to, so the two
#'   produce data of different difficulty.
#' - `midpoint`: `jitter` (non-negative whole number, default 0).
#' - `extreme`: `p_high` (0..1, default 0.5).
#' - `diagonal`: `step` (positive whole number, default 1), `start` (1..K),
#'   `bounce` (logical, default `FALSE`), `lo` and `hi` (the two positions in 1..K the walk
#'   turns between, defaulting to the scale ends -- positions, **not** raw response values,
#'   so a pair means the same fraction of every item's scale), `hold` (whole `>= 1`, default
#'   1: how many presented positions each category is held for, so above 1 the walk writes
#'   runs of that length).
#' - `alternating`: `period` (whole `>= 2`, default 2), `values` (positions in
#'   1..K, **not** raw response values -- or a `period` x items matrix of raw values, one
#'   column per item, which is how a pair stays adjacent on items of different width),
#'   `start_offset` (0..`period` - 1).
#' - `markov`: `transition` (a K x K row-stochastic matrix), `initial` (K probabilities).
#'
#' K is the widest item's number of categories, and a walk position maps onto each item's
#' own range: position 1 is every item's minimum and K its maximum. `markov` is the
#' exception -- one transition matrix is one chain, so a battery whose items differ in
#' response width is a typed error rather than a chain over the narrowest one.
#'
#' **Extent and onset.** Each careless row draws an extent: `full` (whole row), `partial`
#' (sampled onset to the end), or `temporary` (a bounded window, then recovered). The
#' inclusive careless span `[onset_item, offset_item]` is `[1, p]` for full; partial samples
#' its onset from `onset_window` (default `round(c(0.3, 0.8) * p)`) and runs to `p`; temporary
#' additionally samples an offset of at most `p - 1`, leaving a recovery tail of at least one
#' item (hence needs at least three items). Both content overwrite and time shift are confined
#' to the span.
#'
#' **Response times.** Lognormal per-item times with a per-respondent pace intercept
#' (`respondent_sd`), so attentive and careless distributions overlap. Careless rows shift to
#' the careless log-mean inside their span only. Defaults (attentive median 8 s/item; careless
#' median 1.5 s/item, below the 2 s/item page-screening floor of Bowling et al. 2023;
#' `sigma = 0.5`; `respondent_sd = 1.2`) are conventions, not estimates, overridable via
#' `timing`. The `speeded` truth column records rows carrying careless times: every `speeder`
#' row plus the `prop_speeded` share of content-careless rows (default 1). Set
#' `prop_speeded < 1` to plant "slow careless" rows (careless content at attentive pace).
#'
#' **Attention checks.** With `n_checks > 0`, separate five-point instructed-response checks
#' are generated (never written into `$responses`): careless rows fail each with
#' `p_fail_careless`, attentive rows with `p_fail_attentive` (defaults 0.75 / 0.05).
#' Failure is per-check independent, so one check overlaps the groups but the failed-check
#' count separates them sharply with several checks (AUC near 1.0 at 8). Lower
#' `p_fail_careless` for a realistic power analysis. Speeders are careless rows, so they also
#' fail at `p_fail_careless`.
#'
#' **Reproducibility.** With `seed`, the generator runs on a local RNG state (the session
#' stream is saved and restored); the same seed reproduces the object bytewise.
#'
#' **One seed and two sample sizes are two data sets, not one nested inside the other.** The
#' traits and the residuals are drawn column by column, so where a respondent sits in the
#' stream depends on `n`: three calls at three sizes give three data sets that do not
#' correspond row for row, and respondent 7 is a different person in each. For a
#' nested series, draw **once at the largest `n`** and read the leading rows -- the attentive
#' layer is row-local and nothing it resolves depends on `n`. The careless set and the
#' `perturb` carriers are not row-local: each is drawn once over all `n` rows, so a prefix
#' carries a random share of them rather than the share you asked for.
#'
#' **A null-selection arm is `anchor = <score>, link = 0`, not `anchor = NULL`.** Naming an
#' `anchor` switches the careless set from a plain sample to a weighted race, so an anchored
#' call and an unanchored one are two different draws and pick the same respondents only by
#' chance. At `link = 0` the race has flat weights and is a uniform sample, so it and a
#' `link != 0` arm run off the same uniforms and differ by `link` alone -- which is what makes
#' the pair a contrast rather than two runs at one seed.
#'
#' @param n Positive whole number of respondents.
#' @param items Data frame describing the battery, one row per item: `scale`
#'   (character, defines the factor structure), `max` (largest response option,
#'   required), and optionally `min` (default 1) and `reverse_keyed` (logical).
#'   Heterogeneous ranges allowed. Returned untouched as `$items`.
#' @param prevalence Number in `[0, 1]` (default 0.2). Share made careless;
#'   exactly `round(n * prevalence)` rows (round half to even).
#' @param patterns Named numeric vector of pattern weights summing to 1, over
#'   `random`, `straightline`, `midpoint`, `extreme`, `diagonal`,
#'   `alternating`, `markov`, `speeder`. `NULL` (default) weights all equally.
#' @param pattern_params Named list of per-pattern knob lists, recorded in
#'   `truth$params`. Names must appear in `patterns`.
#' @param prop_partial,prop_temporary Numbers in `[0, 1]` summing to at most 1 (both default
#'   0). Shares of careless rows with `partial` / `temporary` extent, as exact counts like
#'   `prevalence`; `prop_partial` applied first, `prop_temporary` takes the remainder, the
#'   rest are `full`.
#' @param prop_speeded Number in `[0, 1]` (default 1). Share of content-careless rows (every
#'   style except `speeder`) that also answer at careless speed; the rest are "slow careless"
#'   (careless content, attentive pace). `speeder` rows always speed and attentive rows never,
#'   so default 1 means every careless row speeds (an exact count, no extra RNG).
#' @param onset_window Optional two whole numbers `c(lo, hi)` inside `[1, p]`: the sampling
#'   range for partial / temporary onsets. `NULL` (default) uses `round(c(0.3, 0.8) * p)`.
#' @param loadings,factor_cor,thresholds Optional GRM overrides: a `p x m` loading matrix
#'   (supplied **keyed-positive** -- magnitudes; reverse-keyed rows are negated internally, so
#'   all-negative reverse rows are a typed error, not double-negated forward data), an `m x m`
#'   factor correlation matrix, and a per-item list of strictly increasing threshold vectors.
#'   `thresholds` is mutually exclusive with `marginals`.
#' @param marginals Target observed distribution(s): a preset (`"peaked"`, `"uniform"`,
#'   `"skewed_right"`, `"skewed_left"`, `"bimodal"`), an explicit probability vector, or a
#'   per-scale / per-item spec. Default `"peaked"`. Met exactly (large-sample limit) only under
#'   `trait_distribution = "normal"`; otherwise the realised marginal drifts -- supply raw
#'   `thresholds` to pin it (mutually exclusive with `marginals`).
#' @param trait_distribution One of `"normal"`, `"skew_normal"`, `"t"`,
#'   `"bimodal"` for the latent traits.
#' @param trait_params Named list of distribution parameters (e.g.
#'   `list(df = 5)` for `"t"`).
#' @param timing Named list overriding response-time parameters `mu_att`, `mu_car` (log-mean
#'   seconds per item, attentive / careless), `sigma` (cell-level log-SD), `respondent_sd`
#'   (pace-intercept SD), `min_seconds` (strictly positive floor). Unknown names error.
#' @param items_per_page Page structure for `$page_seconds`: `NULL` (default) puts each
#'   contiguous run of `items$scale` on its own page; a single whole number chunks uniform
#'   pages of that size (last page takes the remainder); a vector of positive counts summing to
#'   the item count is used verbatim.
#' @param n_checks Non-negative whole number of attention checks (default 0:
#'   `$checks` and `$pass` are `NULL`).
#' @param p_fail_careless,p_fail_attentive Numbers in `[0, 1]`: per-check
#'   failure probabilities for careless and attentive rows.
#' @param generator Which attentive-data engine to use: `"grm"` (default) is the package's
#'   own graded response model and needs nothing installed; `"efa"` routes to
#'   `EFAtools::efa_simulate()`, which adds controlled model error and returns the
#'   population correlation matrix. See **Generators**.
#' @param generator_params Named list forwarded to the `"efa"` route: `model_error`
#'   (default `"CB"`), `target_rmsea` (default 0.05), `target_cfi`, `match`. A typed error
#'   on the `"grm"` route, which reads none of them.
#' @param order The administration order the careless span is planted in: `NULL` (default,
#'   each item shown in its own column position), one position per item as a vector or an
#'   `n x p` matrix, or a list spec such as `list(rule = "blocked")` or
#'   `list(rule = "permute", per = "respondent")`. Returned as `$order`, ready for
#'   [cier_prepare()]. `"lost"` is a typed error: a span cannot be planted in a sequence you
#'   decline to name.
#' @param perturb Optional [cier_perturb()] spec: transformations applied to **clean** rows
#'   -- response styles and intermittent inattention. They are never counted as careless;
#'   the masks come back in `$perturb`.
#' @param anchor Optional anchoring score relating carelessness to something the data
#'   measures: one finite number per respondent, or the name(s) of a scale in `items`, whose
#'   mean **keyed** response is then used. `NULL` (default) draws the careless set at random.
#'   Taken before any `perturb` transformation.
#' @param link Number (default 0): how strongly carelessness relates to `anchor`. A **log
#'   relative selection-weight coefficient**, not a logistic odds ratio -- see
#'   [cier_contaminate()], and read the realised association off
#'   `attr(x, "generator")$selection$point_biserial`.
#' @param replicate Positive whole number (default 1): which replicate this call produces.
#'   It keys every draw stream, so a Monte-Carlo loop holds `seed` fixed and advances
#'   `replicate`: each call then draws a new dataset, and a call at a given `seed` and
#'   `replicate` still reproduces bytewise in any order, so a parallelised or resumed loop
#'   cannot drift. It also enters the careless count as
#'   `floor(t*n*p) - floor((t-1)*n*p)`, so looping over it makes average realised prevalence
#'   converge to `prevalence` instead of rounding the same way every time.
#' @param seed Optional single whole number. Seeds the generator locally; the
#'   result reproduces bytewise.
#'
#' @return A `cier_sim` object: a list with `$responses` (n x p raw integer
#'   matrix), `$items` (untouched), `$order` (the administration order the span was planted
#'   in, ready for [cier_prepare()]), `$seconds` (total time per respondent),
#'   `$page_seconds` with `$items_per_page`, `$checks` and `$pass` (or `NULL`),
#'   `$perturb` (one record per clean-row transformation family -- who carried it, and the
#'   cells it ran on and moved -- or `NULL`),
#'   and `$truth` -- one row per respondent with `careless`, `pattern`
#'   (`"attentive"` on clean rows), `extent` (`"none"` / `"full"` / `"partial"` /
#'   `"temporary"`), `onset_item` and `offset_item` (the inclusive careless span in
#'   **presented positions**, which are the column indices under the default order; `NA`
#'   on attentive rows), `speeded` (carries careless times -- see `prop_speeded`),
#'   and `params` (applied pattern knobs, a list-column: drop or serialize before
#'   `write.csv()`). Generator metadata (the engine that drew the responses in
#'   `$generator`, plus loadings, thresholds, residual variances, the latent traits,
#'   resolved timing, failure probabilities, how the careless set was selected, the
#'   replicate, the seed) is attached as the `"generator"` attribute.
#'
#' @references
#' Bowling, N. A., Huang, J. L., Brower, C. K., & Bragg, C. B. (2023). The
#' quick and the careless: The construct validity of page time as a measure of
#' insufficient effort responding to surveys. *Organizational Research
#' Methods*, 26(2), 323-352. \doi{10.1177/10944281211056520}
#'
#' Bruhlmann, F., Petralito, S., Aeschbach, L. F., & Opwis, K. (2020). The
#' quality of data collected online: An investigation of careless responding
#' in a crowdsourced sample. *Methods in Psychology*, 2, 100022.
#' \doi{10.1016/j.metip.2020.100022}
#'
#' Curran, P. G. (2016). Methods for the detection of carelessly invalid
#' responses in survey data. *Journal of Experimental Social Psychology*, 66,
#' 4-19. \doi{10.1016/j.jesp.2015.07.006}
#'
#' Goldammer, P., Stöckli, P. L., Escher, Y. A., Annen, H., Jonas, K., &
#' Antonakis, J. (2024). Careless responding detection revisited: Accuracy of
#' direct and indirect measures. *Behavior Research Methods*, 56(8), 8422-8449.
#' \doi{10.3758/s13428-024-02484-3}
#'
#' Huang, J. L., Curran, P. G., Keeney, J., Poposki, E. M., & DeShon, R. P.
#' (2012). Detecting and deterring insufficient effort responding to surveys.
#' *Journal of Business and Psychology*, 27(1), 99-114.
#'
#' Schroeders, U., Schmidt, C., & Gnambs, T. (2022). Detecting careless
#' responding in survey data using stochastic gradient boosting.
#' *Educational and Psychological Measurement*, 82(1), 29-56.
#' \doi{10.1177/00131644211004708}
#'
#' Voss, N. M. (2024). The effects of careless responding on the fit of
#' confirmatory factor analysis and item response theory models. *Behavior
#' Research Methods*, 56(2), 577-599. \doi{10.3758/s13428-023-02074-9}
#'
#' Welz, M., & Alfons, A. (2023). When respondents don't care anymore:
#' Identifying the onset of careless responding. *arXiv:2303.07167*.
#' \doi{10.48550/arXiv.2303.07167}
#'
#' @seealso [cier_score()] to score the responses, [cier_total_time] and
#'   [cier_page_time] for the timing slots.
#' @export
#' @examples
#' items <- data.frame(scale = rep(c("E", "A", "C"), each = 4L), max = 5)
#' sim <- cier_simulate(n = 120, items, prevalence = 0.2, seed = 2026)
#' sim
#'
#' # Score the planted rows against the truth the generator recorded. Hand the order back
#' # with the responses: the onset was planted over the sequence each respondent saw, so
#' # the sequence indices need that sequence to find it.
#' scores <- cier_score(sim$responses, sim$items, order = sim$order,
#'                      seconds = sim$seconds)
#' tapply(scores$value[, "cier_longstring"], sim$truth$careless, median)
#'
#' # The generator kept every respondent's true trait, so you can ask what the screen
#' # RECOVERED and not only whom it flagged. A logical keep vector, never `-drop`:
#' # a run that flags nobody would empty the matrix instead of keeping it whole.
#' traits <- attr(sim, "generator")$traits
#' cuts <- suppressWarnings(cier_find_cutoff(scores, method = "percentile"))
#' drop <- cier_flagged_cases(cier_flag(scores, cuts, kappa = 1))
#' keep <- !(seq_len(nrow(traits)) %in% drop)
#' e_score <- rowMeans(sim$responses[, items$scale == "E"])
#' c(unscreened = cor(traits[, "E"], e_score),
#'   screened = cor(traits[keep, "E"], e_score[keep]))
#'
#' # Randomise the layout per respondent, and the same call still measures real runs.
#' rotated <- cier_simulate(n = 120, items, prevalence = 0.2, seed = 2026,
#'                          order = list(rule = "permute", per = "respondent"))
#' rotated_scores <- cier_score(rotated$responses, rotated$items,
#'                              order = rotated$order, methods = "cier_longstring")
#' tapply(rotated_scores$value[, "cier_longstring"], rotated$truth$careless, median)
cier_simulate <- function(n, items, prevalence = 0.2, patterns = NULL,
                          pattern_params = list(), prop_partial = 0,
                          prop_temporary = 0, prop_speeded = 1,
                          onset_window = NULL,
                          loadings = NULL, factor_cor = NULL,
                          thresholds = NULL, marginals = NULL,
                          trait_distribution = "normal",
                          trait_params = list(), timing = list(),
                          items_per_page = NULL, n_checks = 0L,
                          p_fail_careless = 0.75, p_fail_attentive = 0.05,
                          generator = c("grm", "efa"), generator_params = list(),
                          order = NULL, perturb = NULL, anchor = NULL, link = 0,
                          replicate = 1L, seed = NULL) {
  call <- rlang::current_env()
  check_count(n, "n", call = call)
  it <- check_items_simulate(items, NROW(items), arg = "items", call = call)
  p <- length(it$scale)
  generator <- check_choice(generator[[1L]], "generator", c("grm", "efa"), call)
  check_number(prevalence, "prevalence", lower = 0, upper = 1, call = call)
  check_number(prop_speeded, "prop_speeded", lower = 0, upper = 1, call = call)
  if (is.null(patterns)) {
    patterns <- sim_default_patterns()
  }
  patterns <- sim_validate_patterns(patterns, call)
  sim_check_lattice(names(patterns)[patterns > 0], it$min, it$max, "patterns", call)
  sim_check_pattern_params(pattern_params, names(patterns), call = call)
  perturb <- check_perturb(perturb, call = call)
  check_number(link, "link", call = call)
  check_count(replicate, "replicate", call = call)
  if (!is.null(seed)) {
    check_int(seed, "seed", call = call)
  }
  sim_check_generator_args(generator, generator_params, thresholds, trait_distribution,
                           trait_params, call)
  sim_validate_shares(prop_partial, prop_temporary, n_checks, p_fail_careless,
                      p_fail_attentive, call)
  # The administration order is resolved next, on its own substream, so it takes no draw from
  # the generator's stream at any layout level. `resolve_order` reads only the SHAPE of the
  # response matrix, which does not exist yet -- hence the placeholder. Everything above is
  # validated first because a generated layout is the first thing in the call that can draw.
  admin <- contaminate_order(sim_check_order(order, call), items, matrix(0L, n, p),
                             "order", seed, replicate, call)
  positions <- contaminate_positions(admin, n, p)
  len <- positions$length
  sim_validate_window(prop_temporary, onset_window, len, call)
  resolved_timing <- sim_resolve_timing(timing, call)
  pages <- sim_resolve_pages(items_per_page, it$scale, call)
  run <- function() {
    attentive <- if (identical(generator, "efa")) {
      sim_efa_with_metadata(n, items, loadings, factor_cor, marginals, generator_params,
                            seed, it, call)
    } else {
      sim_attentive_with_metadata(
        n, items, loadings = loadings, factor_cor = factor_cor,
        thresholds = thresholds, marginals = marginals,
        trait_distribution = trait_distribution, trait_params = trait_params,
        validated_items = it, call = call
      )
    }
    # Clean-row transformations, each on its own substream: the generated matrix they run on
    # is the baseline a detector is scored against, and neither family is careless. The
    # anchoring score is taken on the copy BEFORE them, so selection cannot be contaminated
    # by the shift it is selecting for.
    perturbed <- sim_perturb(attentive$responses, perturb, it, positions, seed, replicate)
    z <- contaminate_anchor(anchor, attentive$responses, sim_anchor_items(it, items, p),
                            n, link, call)
    truth <- sim_build_plan(n, len, prevalence, patterns,
                            prop_partial = prop_partial,
                            prop_temporary = prop_temporary,
                            onset_window = onset_window,
                            pattern_params = pattern_params,
                            z = z, link = link, replicate = replicate, call = call)
    responses <- sim_apply_patterns(perturbed$responses, it, truth,
                                    positions$position, call = call)
    # speeded = every speeder row plus the prop_speeded share of content-careless rows.
    # At prop_speeded = 1 this draws nothing, so the default stream is unchanged.
    truth$speeded <- sim_draw_speeded(truth$careless, truth$pattern, prop_speeded)
    # The careless run's CELLS, not its column range: the span is in presented positions, so
    # the time shift has to land on the same cells the content overwrite did.
    speeded_cells <- contaminate_applied(truth$speeded, truth$onset_item,
                                         truth$offset_item, positions$position,
                                         "sustained", NULL)
    cells <- sim_times_lognormal(n, p, truth$speeded, truth$onset_item,
                                 truth$offset_item, timing = resolved_timing,
                                 call = call, cells = speeded_cells)
    direct <- sim_direct_checks(n, truth$careless, n_checks,
                                p_fail_careless, p_fail_attentive,
                                call = call)
    truth <- truth[, c("careless", "pattern", "extent", "onset_item",
                       "offset_item", "speeded", "params")]
    list(metadata = attentive$metadata, truth = truth, responses = responses,
         cells = cells, direct = direct, perturb = perturbed$records,
         selection = list(rule = if (is.null(z)) "uniform" else "score", link = link,
                          anchor = z,
                          point_biserial = contaminate_point_biserial(z, truth$careless)))
  }
  # Non-NULL seed runs the draw under a local seed and restores the caller's RNG on exit;
  # NULL draws from the ambient stream. Nothing below draws RNG. The seed is keyed by the
  # replicate, so holding one seed and advancing the replicate gives a new dataset rather
  # than the same one again.
  result <- with_local_seed(replicate_stream_seed(seed, replicate), run)
  generator <- c(result$metadata,
                 list(timing = resolved_timing,
                      p_fail_careless = p_fail_careless,
                      p_fail_attentive = p_fail_attentive,
                      selection = result$selection,
                      replicate = as.integer(replicate),
                      seed = seed))
  obj <- new_cier_sim(
    responses = result$responses, items = items, order = admin,
    seconds = rowSums(result$cells),
    page_seconds = sim_page_totals(result$cells, pages),
    items_per_page = pages,
    checks = result$direct$checks, pass = result$direct$pass,
    truth = result$truth, perturb = result$perturb, generator = generator
  )
  validate_cier_sim(obj, call = call)
  obj
}

# The `items` shape the anchoring score reads: the scale blocks it averages over, and the
# keying it reflects them with. A scale score that ignores keying is not the score whose mean
# a screening decision biases, which is the only reason keying is read here at all.
sim_anchor_items <- function(it, items, p) {
  list(scales = prepare_scale_map(items, TRUE, p), reverse_keyed = it$reverse_keyed,
       min = it$min, max = it$max)
}

# Run the clean-row transformations, or record that none were asked for.
sim_perturb <- function(responses, perturb, it, positions, seed, replicate) {
  if (is.null(perturb)) {
    return(list(responses = responses, records = NULL))
  }
  perturb_apply(responses, perturb, it$min, it$max, it$reverse_keyed, positions,
                seed, replicate)
}

# Each route refuses the other's arguments rather than accepting knobs it will not read: a
# caller who set a trait distribution and got normal traits anyway would have a silently
# different design. Pure, so it is hoisted above the local seed with every other check.
sim_check_generator_args <- function(generator, generator_params, thresholds,
                                     trait_distribution, trait_params, call) {
  if (identical(generator, "efa")) {
    return(sim_efa_reject_grm_args(thresholds, trait_distribution, trait_params, call))
  }
  if (length(generator_params) > 0L) {
    cier_abort(
      "cier_error_input",
      c("{.arg generator_params} is only read by {.code generator = \"efa\"}.",
        "i" = "The graded response model is parameterised by {.arg loadings}, \\
               {.arg factor_cor} and {.arg marginals} or {.arg thresholds}."),
      data = list(arg = "generator_params"), call = call
    )
  }
  invisible(NULL)
}

# The generated responses carry no column names, so there is nothing for a NAMED order to be
# matched against. Refused rather than bound positionally: cier_prepare() matches such a
# vector by name and errors on a stray one, and silently taking a different reading of the
# same argument here would plant the careless run in a sequence the caller did not describe.
sim_check_order <- function(order, call) {
  named <- if (is.matrix(order)) colnames(order) else names(order)
  if (!is.null(named) && (is.numeric(order) || is.matrix(order))) {
    cier_abort(
      "cier_error_input",
      c("{.arg order} carries item names, which cannot be matched here.",
        "i" = "Simulated responses have no column names to match against, so supply the \\
               positions in the row order of {.arg items} and drop the names."),
      data = list(arg = "order", observed = utils::head(named, 5L)), call = call
    )
  }
  order
}
