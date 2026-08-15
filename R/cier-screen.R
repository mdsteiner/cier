# cier_screen() combiner: wrapper, constructor, and print / as.data.frame methods.
# Orchestration and collapse helpers live in R/screen-combiner.R.

# `methods` is derived from the indices that ran; flag count and rate are derived on
# print, never stored. The four tables pair up: flags / status are respondent x index
# (what each index did, and its name), votes / evidence respondent x vote (what each
# construct did, and how much of the battery could speak). `k` is the resolved threshold,
# 1 under rule = "any".
new_cier_screen <- function(indices, design, flags, status, vote_group, votes,
                            evidence, agreement, skipped, notes, unresolved, rule,
                            k, n_respondents) {
  ran <- names(indices)
  if (is.null(ran)) {
    ran <- character(0L)
  }
  structure(
    list(indices = indices, flags = flags, status = status,
         vote_group = vote_group, votes = votes, evidence = evidence,
         agreement = agreement, skipped = skipped, notes = notes,
         unresolved = unresolved, rule = rule, k = k, methods = ran,
         n_respondents = n_respondents, design = design),
    class = "cier_screen"
  )
}

#' Screen a dataset with the indirect C/IER index battery
#'
#' Runs the package's default detection indices over one response dataset and returns
#' a transparent flag table plus a cross-index agreement diagnostic. It is an
#' orchestrator, not a new statistic: every index it runs is identical to calling that
#' index directly. It produces no single careless/not label -- it reports the count of
#' flagged constructs and the agreement diagnostic, and the researcher thresholds.
#'
#' @details
#' **What runs by default.** Ten indices run in package order. Six need only
#' `responses` ([cier_longstring()], [cier_irv()], [cier_psychsyn()],
#' [cier_psychant()], [cier_mahalanobis()], [cier_person_total()]); four also need
#' `items` ([cier_even_odd()], [cier_personal_reliability()], [cier_gnormed()],
#' [cier_ht()]). `$skipped` records, with a reason, each metadata index when `items` is
#' `NULL` and any index hitting a typed backend limit on otherwise-valid data (the
#' single-`Ncat` contract for [cier_gnormed()] on mixed formats), so one index's limit
#' never aborts the battery. A genuinely malformed `items` frame is not skipped -- its
#' typed error surfaces.
#'
#' **Adding the timing, attention and sequence votes.** Five further indices read data
#' the response matrix does not carry, or duplicate a construct the battery already
#' counts, so none of them joins the default run. Supply a payload and its index runs
#' as a full member -- in `$indices`, `$flags`, `$votes`, `$agreement`, the printed
#' table, and `control` -- exactly like any other:
#'
#' | argument(s) | index | vote |
#' |---|---|---|
#' | `seconds` | [cier_total_time()] | `timing` |
#' | `page_seconds` + `items_per_page` | [cier_page_time()] | `timing` |
#' | `checks` + `pass` | [cier_attention()] | `cier_attention` |
#'
#' The two sequence indices ([cier_autocorrelation()], [cier_lazr()]) need only
#' `responses`, so nothing signals intent for them: name them in `methods` to opt in.
#' Naming any of the five in `methods` without its payload records a skip with a reason
#' rather than aborting. Every payload must carry one row per respondent (a differing
#' count is a typed error) **in the row order of `responses`** -- nothing can verify
#' the order for you, so subset and sort every payload alongside `responses`.
#'
#' Goldammer et al. (2024) rank direct measures above the whole indirect battery, and
#' Ward & Meade (2023) call total completion time the strongest single signal on fully
#' careless protocols, so supply these payloads when the survey platform exported them.
#'
#' **What the design can support, before it is run.** The screen audits the design first
#' and leaves the result on `$design` (a [cier_prepare()] object): which indices this data
#' can carry and why not, which cutoff rules could cut each index's scores, and which
#' review budgets this `n` can resolve. Every skip the screen can foresee is read off it,
#' so `$skipped` and `$design` cannot tell different stories about what ran; a backend
#' limit the audit could not see in advance is still caught when the index raises it, with
#' the same reason. It is worth running on its own before a screen, since it answers "what
#' will this battery be able to tell me?" without computing anything. What the screen adds
#' is the half of the eligibility question that needs the scores to exist: `$design$cells`
#' arrives decided.
#'
#' **Mixed response formats.** Only [cier_gnormed()] requires a single number of
#' response categories across items (Niessen et al., 2016), so the screen skips it on
#' mixed-format data. Other indices run on differing ranges, but published validation
#' (Curran, 2016) is almost entirely on uniform formats, so interpret mixed-format
#' screens with care. Caveat: a respondent who always picks the same option position
#' produces varying raw values across blocks of differing range, so the consistency
#' indices' zero-variance abstention no longer catches such straightliners -- pair them
#' with [cier_longstring()] and [cier_irv()].
#'
#' **Selecting indices.** Goldammer et al. (2024) report resampled personal reliability
#' as the single strongest indirect indicator, so weaker indices can be off-selected
#' (`methods = "cier_personal_reliability"`). Tune any index through `control`: a named
#' list keyed by method id whose entries are argument lists spliced into that index's
#' call -- e.g. `control = list(cier_irv = list(share = 0.10))`.
#'
#' **Reproducibility.** Two members draw random numbers -- resampled personal
#' reliability and the person-fit Monte-Carlo nulls -- so pass `seed` to fix them.
#' One `seed` covers the whole battery (a `control` seed on an individual index still
#' wins), and the caller's random stream is restored afterwards, so a screen never
#' disturbs the surrounding script. An ambient `set.seed()` before the call works too;
#' `seed` is the version you can read off the call.
#'
#' Each random member draws from its own substream, derived from `seed` and that
#' index's name, so its scores and cutoff do not depend on which *other* indices you
#' asked for: narrowing `methods` leaves every surviving index exactly where it was.
#' Sweeping the battery is therefore comparable across runs. An ambient `set.seed()`
#' gives no such guarantee -- it puts the members on one stream, in run order.
#'
#' **Scores without cutoffs.** `cutoff = "none"` runs every selected index for its
#' `$value` and resolves no cutoff at all: `$flagged` is `NA` throughout (nobody was
#' evaluated -- not `FALSE`), the printed table reads `-- / n (scores only)`, and there
#' is no `$agreement`. It is for a pipeline that applies its own cutoff layer and would
#' otherwise pay for one it discards -- most of a [cier_gnormed()] call is its
#' Monte-Carlo null. Mutually exclusive with `share` and with any per-index cutoff
#' argument in `control`. To spare one expensive index only, put it in `control`
#' instead (`control = list(cier_gnormed = list(cutoff = "none"))`): that index is
#' scored, its vote leaves `$agreement`, and the rest of the battery still flags.
#'
#' **The combiner (transparent, no model).** Each index contributes one per-respondent
#' flag (`$flags`, a respondent x index table, `NA` where the index abstains).
#' Correlated indices then collapse to one vote: those sharing a vote group fuse into a
#' single vote firing when any member flagged the respondent. Two groups are shared in
#' the default battery, so its ten indices cast eight votes; a third opens up once the
#' timing payloads arrive:
#'
#' - `consistency` -- [cier_even_odd()] + [cier_personal_reliability()], one
#'   internal-consistency construct.
#' - `straightlining` -- [cier_longstring()] + [cier_irv()], plus
#'   [cier_autocorrelation()] and [cier_lazr()] when opted in: one construct,
#'   repetitive and range-compressed responding. All four flag near-identical people
#'   (pairwise phi 0.84-1.00 on `bfi_careless`, 0.70-1.00 on a 20%-careless
#'   [cier_simulate()] sample); on `bfi_careless` they flag 26 distinct respondents
#'   between them, against 25 for longstring alone.
#' - `timing` -- [cier_total_time()] + [cier_page_time()] when their payloads arrive.
#'   Every total-time flag was also a page-time flag on both simulated samples, so the
#'   whole-survey floor adds no one the page-level floor missed; a speeder casts one
#'   vote, not two.
#'
#' Two pairs were examined and deliberately left as separate votes: [cier_psychsyn()] /
#' [cier_psychant()] (one pairing method, but the synonym and antonym tails catch
#' different people -- phi = 0.17 / 0.12 on those two samples, scored at
#' `critical_r = 0.3`, since at the default 0.6 neither index finds a pair on either)
#' and [cier_gnormed()] / [cier_ht()] (both nonparametric person-fit, phi = 0.23 /
#' 0.04). [cier_attention()] votes alone: a failed check is direct evidence, not
#' another reading of the response pattern. Pass `vote_group` to impose your own
#' grouping. Collapsed votes are in `$votes`; flagged constructs per respondent is
#' `rowSums(votes)`.
#'
#' **Abstention is not clearance.** An index that abstains for a respondent contributes
#' `NA` to `$flags`, and the collapse turns that into a `FALSE` vote -- "this vote did not
#' fire", which in `$votes` is indistinguishable from "this vote ran and cleared them".
#' The gap matters most where it is least visible: the consistency family
#' ([cier_even_odd()], [cier_personal_reliability()], [cier_psychsyn()],
#' [cier_psychant()], [cier_person_total()], [cier_ht()]) are within-person correlations,
#' undefined at zero variance, so they abstain on exactly the invariant rows a
#' straightliner produces. Five of the default battery's eight votes therefore fall silent
#' on the respondents they should be loudest about.
#'
#' `$evidence` records, per respondent, how much of the battery could evaluate them:
#' `n_eligible` (votes with at least one member that produced a flag), `n_flagging` (votes
#' that fired), `n_abstained` (the rest -- every member abstained, resolved no cutoff, or
#' was asked for scores only), and `status`. Counting is over *votes*, not indices, so a
#' construct the battery measures four times is one piece of evidence -- and over the
#' votes that **ran**, so an index in `$skipped` never had a vote to abstain from and is
#' invisible here. Read `n_eligible` against `$skipped` when comparing screens.
#' `$status` is the
#' per-index companion: `$flags` with every cell named, separating `"flagged"` /
#' `"cleared"` from the three ways a flag can be `NA` -- `"abstained"` (no score for this
#' respondent), `"unresolved"` (the index scored but resolved no cutoff) and
#' `"not_requested"` (`cutoff = "none"`).
#'
#' **`rule`: which non-flagged respondents count as cleared.** `"any"` (default) flags at
#' one vote, as before. `"k_of_eligible"` flags at `k` of the votes able to evaluate that
#' respondent, and gives a respondent with fewer than `k` eligible votes the status
#' `"partial_evidence"`: not evaluable, and in particular *not cleared*. The flagged set
#' is the same either way -- a vote that fires is by construction an eligible one, so
#' `which(screen$evidence$status == "flagged")` equals
#' `cier_flagged_cases(screen, min_votes = k)` under both rules. What changes is only what
#' the screen refuses to call clean.
#'
#' That is the difference from a low vote count under `"any"`. A respondent with one
#' eligible vote that did not fire is `"cleared"` under `"any"` -- the rule needed one
#' vote and got it. Under `"k_of_eligible"` with `k = 2` the same respondent is
#' `"partial_evidence"`: two votes were needed, one could speak, and the battery says
#' nothing about them in either direction. `rowSums($votes)` alone conflates the two,
#' because it has no denominator.
#'
#' **Unresolved cutoffs.** An index can score respondents yet resolve no cutoff -- most
#' often a percentile index on a sample too small for the requested tail (`share = 0.01`
#' needs 100 finite scores), but also a Monte-Carlo null that degenerates. Nobody was
#' evaluated against it, so its `flagged` is `NA` throughout -- never a `FALSE` that
#' would read as "evaluated everyone, flagged nobody". `$unresolved`
#' (`data.frame(method, reason, n_used, n_required)`) records every such index, `print()`
#' shows `-- / n (cutoff unresolved)` in place of a flag rate with the reason under
#' *Notes*, and the vote is dropped from `$agreement` (see below). `cutoff = "none"`
#' flags `NA` for the same reason, but no cutoff was ever asked for there, so it leaves
#' `$unresolved` empty; `$indices[[m]]$cutoff_method` is what tells the two apart.
#'
#' **Agreement, not a per-index rate.** An empirical-percentile cutoff flags its target
#' rate by construction, so a per-index flag rate is tautological. `$agreement` instead
#' reports, for each level k, the observed share flagged by at least k votes beside a
#' baseline: the share that would reach k votes if each vote fired at its realised rate
#' but on unrelated respondents (the exact Poisson-binomial tail of `colMeans(votes)`).
#' `print()` labels that column *baseline*; in the object it is
#' `$agreement$agreement$expected`.
#'
#' **The baseline is descriptive, not a test.** Overlap above it is not evidence of
#' careless responding, and the printed table carries no significance marker for that
#' reason. Every percentile cutoff pins its vote's rate at `share` of *this* sample, so
#' the only quantity left free is the overlap -- and any real correlation between
#' indices makes that overlap positive. On a 100%-attentive [cier_simulate()] sample
#' (n = 2000, 40 items, zero careless respondents) the default battery flagged 4.5% of
#' respondents by two or more votes against a 2.6% baseline: a 1.7x "excess" with
#' nothing whatever to detect. The diagnostic says how concentrated this battery's
#' flags are; it cannot say whether the concentration is carelessness. Anchor that
#' judgement to labelled data or to planted truth ([cier_simulate()]).
#'
#' A vote that could not fire for a single respondent is excluded: it is absent evidence,
#' not evidence of attentiveness. That is the same eligibility `$evidence` counts per
#' respondent, so it covers both a vote whose members all resolved no cutoff and one whose
#' members all abstained. `$votes` still carries it (all `FALSE`), so
#' [cier_flagged_cases()] counts are unaffected. The per-vote table
#' (`$agreement$per_vote`) measures `excess` against a null defined only over scored
#' respondents, so when a null-referenced index (Mahalanobis, Gnormed) abstains it is
#' biased low. Only votes cut against a simulated null carry a `null` rate at all
#' (`informative = TRUE`); the rest are percentile rankings, whose rate is fixed by
#' construction and so says nothing. Even for those votes the nominal is approximate,
#' and it errs low on a sample that really does contain careless respondents, so read a
#' positive `excess` as a lower bound.
#'
#' **Interpreting and reporting.** The percentile cutoff is a ranking convention, not a
#' calibrated false-positive rate: it cuts a tail of the size you choose (`share`) and
#' flags at least that share of this sample. Treat exclusion as a researcher decision:
#' report results before and after removing flagged respondents, and show the flag rate
#' across `share` (e.g. 0.01, 0.05, 0.10) -- checking `$unresolved` at the small `share`,
#' where a modest sample cannot cut the tail at all. `vignette("cier")` walks through
#' this.
#'
#' @param responses Numeric matrix (or data.frame / tibble coerced internally), one row
#'   per respondent and one column per item; `NA` marks a missing response. Pass only
#'   item columns -- an ID, label, or free-text column makes the matrix non-numeric (or
#'   silently corrupts every index).
#' @param items Optional item metadata, one row per item aligned to the columns of
#'   `responses` (`scale`, `reverse_keyed`, `max`, optional `min`; see e.g.
#'   [cier_even_odd()]). When `responses` has column names you may give the metadata an
#'   `item` column (or row names) of matching item ids; a mismatch is a typed error.
#'   `NULL` (default) runs only the six matrix-only indices and skips the four metadata
#'   indices with a recorded reason.
#' @param methods Optional character vector of method ids to run. `NULL` (default) runs
#'   the ten-index default battery plus any index whose payload you supplied. Name a
#'   method here to opt it in ([cier_autocorrelation()], [cier_lazr()]) or to run a
#'   subset; an earlier screen's `$methods` saves spelling the battery out, as in
#'   `methods = c(screen$methods, "cier_lazr")` -- but `$methods` lists the indices
#'   that *ran*, so anything that screen skipped stays out of the new one. An unknown
#'   id is a typed error listing the known ids; a known id whose payload is absent is
#'   skipped with a reason.
#' @param control Optional named list of per-index argument overrides, keyed by method
#'   id; each entry is a list of arguments forwarded to that index (e.g. `share`, `alpha`,
#'   `cutoff`, `cutoff_method`, `seed`, `critical_r`, `n_resamples`). Names must be among
#'   the selected methods.
#' @param share Optional battery-wide share of the sample to cut, a number in `(0, 1)`,
#'   forwarded to the percentile-cutoff indices only so you can sweep the flag rate in
#'   one call. `NULL` (default) leaves each index at its own default. It is a review
#'   budget, not an error rate: each percentile cutoff is a quantile of *these* scores,
#'   so it cuts that share of this sample whatever the sample's quality. The calibrated
#'   levels -- `alpha` on [cier_mahalanobis()] (chi-square tail) and [cier_gnormed()]
#'   (Monte-Carlo nominal) -- and the fixed-count cutoffs of longstring (`frac`),
#'   [cier_page_time()] and [cier_attention()] live on their own scales and are not
#'   moved (tune via `control`).
#'   A per-index `control` entry setting `share`, a literal `cutoff`, or another cutoff
#'   knob (`frac_median`, `cutoff_method`) wins.
#' @param cutoff Optional battery-wide cutoff mode. `"none"` runs every selected index
#'   for its `$value` and resolves no cutoff (see *Scores without cutoffs* above); a
#'   [cier_cutoff()] spec cuts every selected index by one named rule, including the
#'   indices whose own default is something else -- so
#'   `cutoff = cier_cutoff("percentile", share = 0.10)` puts longstring, Mahalanobis
#'   and Gnormed on the same review budget as the rest, which `share` alone does not.
#'   A spec some selected index cannot honour is a typed error naming it, raised before
#'   anything runs. `NULL` (default) resolves each index's cutoff as usual. A bare
#'   number is not accepted: the indices are on unrelated scales (a run length, a
#'   correlation, a squared distance, seconds), so one threshold across them is not a
#'   quantity that exists -- put a literal threshold, or score-only for a single index,
#'   through `control`.
#' @param rule How a respondent's votes become a verdict in `$evidence$status`:
#'   `"any"` (default) flags at one vote, `"k_of_eligible"` at `k` of the votes able to
#'   evaluate that respondent and records the rest as `"partial_evidence"` rather than
#'   cleared (see *`rule`* above). Neither changes `$flags`, `$votes` or
#'   [cier_flagged_cases()].
#' @param k Vote threshold for `rule = "k_of_eligible"`; positive whole number, `NULL`
#'   (default) uses 2, the two-construct corroboration convention. It is a review
#'   convention, not a calibrated level. Supplying it under `rule = "any"` is a typed
#'   error rather than a silent no-op.
#' @param seed Optional integer seeding the battery's random members (resampled personal
#'   reliability, the person-fit Monte-Carlo nulls). Each gets its own substream derived
#'   from `seed` and its method id, so no member's result depends on which other indices
#'   ran. Applied locally, so the caller's `.Random.seed` is left as it was; a `control`
#'   seed on an individual index wins. `NULL` (default) draws from the ambient stream.
#' @param vote_group Optional named character vector mapping method ids to vote-group
#'   labels, overriding the package defaults (see *The combiner* above) so you can
#'   justify your own grouping -- e.g.
#'   `c(cier_gnormed = "personfit", cier_ht = "personfit", ...)`. Methods sharing a
#'   label cast one vote; a method with a label of its own votes alone. Every method
#'   being run must appear, and every name must be a known method id (both are typed
#'   errors). `NULL` (default) uses the registry.
#' @param seconds Optional numeric vector of total completion times in seconds, one per
#'   respondent; supplying it adds the [cier_total_time()] vote.
#' @param page_seconds,items_per_page Optional per-page total times (an
#'   `n x pages` matrix, seconds) and the declared item count per page; supplying both
#'   adds the [cier_page_time()] vote. Give the pair or neither.
#' @param checks,pass Optional attention-check responses (one row per respondent, one
#'   column per check) and the list of passing values per check; supplying both adds
#'   the [cier_attention()] vote. Give the pair or neither.
#'
#' @return A `cier_screen`: a list with `indices` (the per-index `cier_index` objects
#'   that ran), `flags` (respondent x index flag table), `status` (respondent x index
#'   cell status, the named form of `flags`), `vote_group` (index-to-construct map),
#'   `votes` (respondent x construct collapsed votes), `evidence`
#'   (`data.frame(respondent, n_eligible, n_flagging, n_abstained, status)`, one row per
#'   respondent), `agreement` (cross-index agreement diagnostic over the votes that
#'   resolved a cutoff, or `NULL` when none did), `skipped`
#'   (`data.frame(method, reason)`), `notes` (`data.frame(method, note)` carrying the
#'   reason behind a `0 / 0` line), `unresolved`
#'   (`data.frame(method, reason, n_used, n_required)`, one row per index that scored but
#'   resolved no cutoff), `rule` and `k` (the verdict rule and its resolved vote
#'   threshold, 1 under `"any"`), `methods` (the indices that ran), `n_respondents`, and
#'   `design` (the [cier_prepare()] record this screen was run against, with its
#'   score-dependent cells decided). Use [as.data.frame()][as.data.frame.cier_screen] for
#'   a tidy table and `print()` for a summary.
#'
#' @references
#' Curran, P. G. (2016). Methods for the detection of carelessly invalid
#' responses in survey data. *Journal of Experimental Social Psychology*, 66,
#' 4-19. \doi{10.1016/j.jesp.2015.07.006}
#'
#' Goldammer, P., Stöckli, P. L., Escher, Y. A., Annen, H., Jonas, K., &
#' Antonakis, J. (2024). Careless responding detection revisited: Accuracy of
#' direct and indirect measures. *Behavior Research Methods*, 56, 8422-8449.
#'
#' Meade, A. W., & Craig, S. B. (2012). Identifying careless responses in survey
#' data. *Psychological Methods*, 17(3), 437-455. \doi{10.1037/a0028085}
#'
#' Niessen, A. S. M., Meijer, R. R., & Tendeiro, J. N. (2016). Detecting
#' careless respondents in web-based questionnaires: Which method to use?
#' *Journal of Research in Personality*, 63, 1-11.
#' \doi{10.1016/j.jrp.2016.04.010}
#'
#' @seealso The index functions [cier_longstring()], [cier_irv()],
#'   [cier_personal_reliability()], [cier_gnormed()], [cier_ht()]
#' @family orchestration
#' @export
#' @examples
#' # First 44 columns are the BFI items, coded 1..5; "_R" marks a reverse-keyed item;
#' # scale is the BFI domain (letters between the "v_BFI_" prefix and the item number).
#' # `seed` fixes the randomised members (RPR resampling, Gnormed's Monte-Carlo null).
#' nm <- names(bfi_careless)[1:44]
#' items <- data.frame(
#'   scale = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
#'   reverse_keyed = grepl("_R$", nm),
#'   max = 5L
#' )
#' screen <- cier_screen(bfi_careless[, 1:44], items, seed = 1)
#' screen
#' head(as.data.frame(screen))
#'
#' # Scores only, no cutoff work anywhere -- for a pipeline with its own cutoff layer.
#' scores <- cier_screen(bfi_careless[, 1:44], items, cutoff = "none")
#' head(as.data.frame(scores))
cier_screen <- function(responses, items = NULL, methods = NULL,
                        control = list(), share = NULL, cutoff = NULL,
                        rule = "any", k = NULL, seed = NULL, vote_group = NULL,
                        seconds = NULL, page_seconds = NULL,
                        items_per_page = NULL, checks = NULL, pass = NULL) {
  call <- rlang::current_env()
  responses <- check_responses(responses, call = call)
  if (!is.null(seed)) check_int(seed, "seed", call = call)
  # Each knob validated before the exclusivity test, so a bad `share` is named as such
  # rather than hidden behind "supply only one of" (mirrors the index wrappers).
  if (!is.null(share)) check_open_unit(share, "share", call = call)
  assert_single_cutoff(list(share = share, cutoff = cutoff), call = call)
  # "any" is k_of_eligible at k = 1, so one integer drives both rules downstream.
  k <- screen_resolve_k(rule, k, call)
  payloads <- screen_check_payloads(responses, seconds, page_seconds,
                                    items_per_page, checks, pass, call)
  # What this design can support, decided ONCE and before anything runs: the battery's
  # skip reasons are read off it below, and the eligibility half is completed from the
  # scores in build_cier_screen(). Audited over every index, not just the selected ones --
  # the design is a property of the data, not of the run.
  design <- build_cier_data(responses, items, payloads, call, decide_cells = FALSE)
  selected <- screen_resolve_methods(methods, payloads, call)
  groups <- screen_resolve_vote_group(vote_group, selected, call)
  screen_check_control(control, selected, call)
  # Splice a battery-wide share into the percentile family; per-index control or a
  # literal cutoff wins (see screen_apply_share). A battery-wide `cutoff` -- score-only
  # mode or one cutoff rule -- splices instead into every index and tolerates no
  # per-index cutoff knob.
  control <- screen_apply_share(control, selected, share, call)
  control <- screen_apply_cutoff(control, selected, cutoff, call)
  # Each random member on its own substream, so which OTHER indices were requested cannot
  # move its result (see splice_stream_seeds).
  control <- splice_stream_seeds(control, selected, seed)
  # Emit the unkeyed warning once here (per-index repeats muffled) when any
  # keying-sensitive index runs.
  if (any(selected %in% cier_methods_requiring_items())) {
    inform_if_unkeyed(items, ncol(responses))
  }
  # The battery seed still wraps the run: it restores the caller's stream, and covers any
  # stochastic path that takes no `seed` of its own. The seeded members re-seed inside
  # themselves from their spliced substream.
  ran <- with_local_seed(seed, function() {
    screen_run_indices(selected, design, responses, items, payloads, control, call)
  })
  out <- build_cier_screen(ran$indices, design, ran$skipped, ran$notes,
                           ran$unresolved, control, groups, nrow(responses), rule, k)
  warn_if_no_evidence(out, call)
  out
}

# ---- print ------------------------------------------------------------------

# Header: indices that ran, respondent count, and votes remaining after the collapse.
screen_header_line <- function(x) {
  ni <- length(x$indices)
  nv <- ncol(x$votes)
  sprintf(
    "%d %s on %d respondent%s; %d vote%s after collapsing shared constructs.",
    ni, if (ni == 1L) "index" else "indices", x$n_respondents,
    if (x$n_respondents == 1L) "" else "s", nv, if (nv == 1L) "" else "s"
  )
}

# One "method: n_flagged / n_scored (pct%)" line per index, tagged with its vote group
# wherever that differs from the method id, so the collapse is visible (and a caller's
# own `vote_group` map legible). An index that resolved no cutoff -- because it could not,
# or because `cutoff = "none"` asked for none -- evaluated nobody, so its count is "--"
# and its rate is replaced by the cause; never a "0.0%" a reader could take for a
# measured flag rate.
screen_index_lines <- function(x) {
  if (length(x$indices) == 0L) {
    return(character(0L))
  }
  noted <- c(x$notes$method, x$unresolved$method)
  body <- vapply(names(x$indices), function(m) {
    n_flagged <- sum(x$flags[[m]], na.rm = TRUE)
    n_scored <- sum(!is.na(x$indices[[m]]$value))
    count <- if (is_score_only(x$indices[[m]])) {
      sprintf("-- / %d (scores only)", n_scored)
    } else if (m %in% x$unresolved$method) {
      sprintf("-- / %d (cutoff unresolved)", n_scored)
    } else {
      # round() before sprintf keeps the %.1f digit platform-stable (format_share_pct).
      pct <- if (n_scored > 0L) {
        sprintf("%.1f", round(100 * n_flagged / n_scored, 1))
      } else {
        "--"
      }
      sprintf("%d / %d (%s%%)", n_flagged, n_scored, pct)
    }
    grp <- if (identical(x$vote_group[[m]], m)) {
      ""
    } else {
      sprintf("  [%s]", x$vote_group[[m]])
    }
    # A "*" marker ties the line to its Notes entry below.
    mark <- if (m %in% noted) "  *" else ""
    sprintf("  %-26s %s%s%s", m, count, grp, mark)
  }, character(1L), USE.NAMES = FALSE)
  c("", "Per-index flags (transparent; not independent votes):", body)
}

# One line per index whose cutoff has respondents sitting exactly ON it -- the tie mass
# the `tie` comparator decides. Omitted entirely when no index has one, which is the
# common case on a continuous score. Without it the per-index counts above look settled
# where they are one argument away from moving: a bounded index cutting at its own extreme
# (the longest-string cut landing on the scale maximum) can put a large group either side.
screen_tie_lines <- function(x) {
  if (length(x$indices) == 0L) {
    return(character(0L))
  }
  tied <- vapply(x$indices, function(ix) sum(index_boundary(ix), na.rm = TRUE),
                 integer(1L))
  live <- names(tied)[tied > 0L]
  if (length(live) == 0L) {
    return(character(0L))
  }
  body <- vapply(live, function(m) {
    ix <- x$indices[[m]]
    n_scored <- sum(!is.na(ix$value))
    disp <- cutoff_display(ix$cutoff)
    sprintf("  %-26s %d / %d sit exactly at %s%s (%s)", m, tied[[m]], n_scored,
            disp$mark, format(disp$value), tie_side_word(ix$tie))
  }, character(1L), USE.NAMES = FALSE)
  c("", "Tie mass at the cutoff (the `tie` rule decides these; see ?cier_cutoff):", body)
}

# "<reason> (n_used available, n_required needed)" -- the count clause only where the
# abstention is about a score count. "%.0f" not "%d": the counts are doubles (a percentile
# n_required can exceed the integer range; see screen_unresolved_row).
screen_unresolved_note <- function(reason, n_used, n_required) {
  counts <- sprintf(" (%.0f available, %.0f needed)", n_used, n_required)
  counts[is.na(n_used) | is.na(n_required)] <- ""
  paste0(reason, counts)
}

# One "* method: reason" line per captured annotation: the psychsyn / psychant no-pairs
# reason, then the unresolved-cutoff causes. Parallel to the skip summary.
screen_notes_lines <- function(notes, unresolved) {
  # A no-pairs note already names the cause; do not repeat its consequence.
  extra <- unresolved[!unresolved$method %in% notes$method, , drop = FALSE]
  body <- c(
    sprintf("  * %s: %s", notes$method, notes$note),
    sprintf("  * %s: %s", extra$method,
            screen_unresolved_note(extra$reason, extra$n_used, extra$n_required))
  )
  if (length(body) == 0L) {
    return(character(0L))
  }
  c("", "Notes:", body)
}

# Per-respondent evidence: the rule in force, how many votes could evaluate a respondent,
# and the verdict split. Without it a respondent nobody could evaluate reads exactly like
# one every vote cleared, and the dead votes named under Notes look like a per-index
# footnote rather than a hole in every respondent's denominator.
#
# Omitted in score-only mode, where no cutoff was asked for anywhere: every respondent is
# "not evaluable" by request, and printing that as a finding would contradict the per-index
# lines already reading "scores only" (the agreement block drops out here for the same
# reason).
screen_evidence_lines <- function(x) {
  if (screen_is_score_only(x$indices)) {
    return(character(0L))
  }
  evidence <- x$evidence
  rule <- x$rule
  k <- x$k
  n_votes <- ncol(x$votes)
  eligible <- evidence$n_eligible
  spread <- if (min(eligible) == max(eligible)) {
    sprintf("%d of %d for every respondent", min(eligible), n_votes)
  } else {
    # format(): an even respondent count can put the median on a half.
    sprintf("median %s of %d (range %d-%d)", format(stats::median(eligible)),
            n_votes, min(eligible), max(eligible))
  }
  counts <- table(factor(evidence$status, levels = cier_evidence_statuses()))
  c("", "Evidence per respondent:",
    sprintf("  Rule: %s -- flagged at >= %d of the votes able to evaluate them.",
            rule, k),
    sprintf("  Votes able to evaluate: %s.", spread),
    sprintf("  %d flagged, %d cleared, %d partial evidence (not evaluable).",
            counts[["flagged"]], counts[["cleared"]],
            counts[["partial_evidence"]]))
}

# Pre-round with round(., 1) BEFORE sprintf: a Poisson-binomial `expected` can land one
# ulp from a %.1f boundary where C's sprintf rounding diverges across platforms and
# breaks the snapshot bytewise. A nonzero share too small to survive rounding prints
# "<0.1%", not a misleading "0.0%".
format_share_pct <- function(p) {
  rounded <- round(100 * p, 1)
  if (p > 0 && rounded == 0) {
    "<0.1%"
  } else {
    sprintf("%.1f%%", rounded)
  }
}

# Observed share flagged by >= k votes beside the no-alignment baseline (the share that
# would reach k votes if each vote fired at its realised rate on unrelated respondents).
# Deliberately unmarked: a gap above the baseline is not evidence of carelessness --
# correlated indices overlap on 100%-attentive samples too (measured: 4.5% observed vs a
# 2.6% baseline at k >= 2 with zero careless respondents), so any marker gated on that
# gap fires on clean data. The trailing caveat says so where the numbers are read.
# `n_votes` is the width of the vote table; when the agreement ran on fewer (votes that
# resolved no cutoff are dropped) the header says so.
screen_agreement_lines <- function(agreement, n, n_votes = NULL) {
  if (is.null(agreement)) {
    return(character(0L))
  }
  ag <- agreement$agreement
  body <- vapply(seq_len(nrow(ag)), function(i) {
    sprintf("  flagged by >= %d vote%s: %d / %d (%s); baseline %s",
            ag$k[i], if (ag$k[i] == 1L) "" else "s",
            round(ag$observed[i] * n), n,
            format_share_pct(ag$observed[i]), format_share_pct(ag$expected[i]))
  }, character(1L))
  scope <- if (!is.null(n_votes) && nrow(ag) < n_votes) {
    sprintf("; %d of %d votes could evaluate anyone", nrow(ag), n_votes)
  } else {
    ""
  }
  # One live vote cannot overlap with anything (observed == baseline by construction),
  # so the caveat would warn about a gap that cannot exist.
  caveat <- if (nrow(ag) > 1L) {
    c("  Attentive samples overlap above this baseline too, so a gap is not by itself",
      "  evidence of careless responding; see ?cier_screen.")
  } else {
    character(0L)
  }
  c("", sprintf("Cross-index agreement (observed vs no-alignment baseline%s):", scope),
    body, caveat)
}

# Header count and one "method: reason" line per skip.
screen_skipped_lines <- function(skipped) {
  head <- sprintf("Skipped: %d", nrow(skipped))
  if (nrow(skipped) == 0L) {
    return(c("", head))
  }
  c("", head, sprintf("  %s: %s", skipped$method, skipped$reason))
}

#' Print a cier screen
#'
#' @param x A `cier_screen` object, as returned by [cier_screen()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cier_screen <- function(x, ...) {
  body <- c(
    screen_header_line(x),
    screen_index_lines(x),
    screen_tie_lines(x),
    screen_notes_lines(x$notes, x$unresolved),
    screen_evidence_lines(x),
    screen_agreement_lines(x$agreement, x$n_respondents, ncol(x$votes)),
    screen_skipped_lines(x$skipped)
  )
  # Render the rule through cli, then cat the body: cli_verbatim() drops empty strings,
  # so the blank-line section separators go through cat(), which keeps them.
  rule <- cli::cli_format_method(cli::cli_rule(left = "cier_screen"))
  cat(rule, body, sep = "\n")
  cat("\n")
  invisible(x)
}

#' Summarise a cier screen
#'
#' The screen's [print()][print.cier_screen] output is its summary, so `summary()`
#' delegates to it.
#'
#' @param object A `cier_screen` object, as returned by [cier_screen()].
#' @param ... Ignored.
#' @return `object`, invisibly.
#' @export
summary.cier_screen <- function(object, ...) {
  print(object)
}

#' Coerce a cier screen to a data frame
#'
#' @details
#' `flagged` mirrors each index verbatim, so an index that resolved no cutoff -- because
#' it could not, or because `cutoff = "none"` asked for none -- contributes `NA`, not
#' `FALSE`: nobody was evaluated against it. The frame is therefore self-describing, and
#' `mean(flagged, na.rm = TRUE)` is a flag rate over the respondents an index actually
#' cut.
#'
#' `boundary` marks the respondents sitting exactly *on* an index's cutoff -- the tie mass
#' the `tie` comparator decides, and the flags that would move if it were set the other
#' way (see [cier_cutoff()]). It is `NA` wherever `flagged` is.
#'
#' @param x A `cier_screen` object.
#' @param ... Ignored.
#' @return A tidy long data frame with one row per respondent x index: columns
#'   `respondent`, `method`, `value`, `flagged`, `boundary`, and `vote_group`.
#' @export
as.data.frame.cier_screen <- function(x, ...) {
  if (length(x$indices) == 0L) {
    return(data.frame(respondent = integer(0L), method = character(0L),
                      value = numeric(0L), flagged = logical(0L),
                      boundary = logical(0L), vote_group = character(0L),
                      stringsAsFactors = FALSE))
  }
  n <- x$n_respondents
  pieces <- lapply(names(x$indices), function(m) {
    ix <- x$indices[[m]]
    data.frame(respondent = seq_len(n), method = m, value = ix$value,
               flagged = ix$flagged, boundary = index_boundary(ix),
               vote_group = unname(x$vote_group[[m]]),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, pieces)
  # Index value vectors can carry the input's row names; reset to plain integers.
  rownames(out) <- NULL
  out
}
