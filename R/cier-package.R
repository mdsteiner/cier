#' cier: detect careless and insufficient-effort responding
#'
#' @description
#' cier computes response-pattern indices on survey data, resolves candidate cutoffs on
#' those scores, and applies the one you choose. Four verbs, in this order:
#' [cier_prepare()] says what your data can support, [cier_score()] computes the indices,
#' [cier_find_cutoff()] resolves every rule the data admits, and [cier_flag()] turns one
#' of them into a review decision. [cier_contaminate()] and [cier_simulate()] build data
#' with known careless rows, to test any of it against.
#'
#' Start with `vignette("cier")`.
#'
#' @section What cier does not do:
#' **It ships no default screening policy.** There is no recommended battery, no
#' recommended cutoff rule and no recommended vote threshold. Which indices to run, where
#' to cut them and how many must agree are your decisions, and they belong in your methods
#' section rather than in a package default. cier exposes the scores as diagnostics; it is
#' not a classifier.
#'
#' **Nothing here reports a probability that a respondent is careless.** There is no
#' `p_careless` field, and no score that may be read as one. Every index is a descriptive
#' statistic of a response pattern; every cutoff is a rule for ranking or fencing those
#' statistics. None of them estimates the quantity that phrase names.
#'
#' **Whether removing the flagged respondents improves anything is a question cier does
#' not answer.** It reports how many people each rule would remove, how far the rules
#' disagree, and who could not be evaluated. What removal then does to a correlation, a
#' reliability coefficient or a factor solution is a sensitivity analysis you run
#' yourself, and cier does not run it for you.
#'
#' @section Four things a result says besides a number:
#' **An abstention is a return value, not an error.** An index that cannot evaluate a
#' respondent returns `NA` with a reason, and the rest of the call still runs. A `0` or a
#' `FALSE` never stands in for "could not be evaluated", because the two would then be one
#' cell. Read an empty flag set as absent evidence rather than as evidence of attention.
#'
#' **A good score is not a clean bill of health either.** [cier_gnormed] answers for a
#' straightliner instead of abstaining, and on many instruments it answers with its best
#' possible value: no abstention, no warning, and a number that reads as care. That is
#' invisible in an abstention count, so [cier_score()] records those respondents
#' separately in `$certified`.
#'
#' **An action is refused where the protocol cannot support it.** An index with no form at
#' the resolution you asked for produces no column at all, and a cutoff rule this call
#' cannot supply the input for produces no row. Both are logged as refusals. A refusal
#' says "this decision cannot be reached here"; an abstention says "it was reached, and
#' the answer is nothing". Folding either into the other would hide a question that was
#' never asked.
#'
#' **A reference value that depends on the item and option counts is tabulated, not
#' extrapolated.** [cier_lazr]'s unpatterned-responding floor is read from a shipped table
#' at the counts you actually scored. Outside the tabulated grid cier says so rather than
#' interpolating a number it did not measure.
#'
#' @references
#' Goldammer, P., Stöckli, P. L., Escher, Y. A., Annen, H., Jonas, K., & Antonakis, J.
#' (2024). Careless responding detection revisited: Accuracy of direct and indirect
#' measures. *Behavior Research Methods*, 56, 8422-8449.
#' \doi{10.3758/s13428-024-02484-3}
#'
#' @name cier-package
"_PACKAGE"
