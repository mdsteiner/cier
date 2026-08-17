
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# cier

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/mdsteiner/cier/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mdsteiner/cier/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/mdsteiner/cier/graph/badge.svg)](https://app.codecov.io/gh/mdsteiner/cier)
<!-- badges: end -->

`cier` detects careless and insufficient-effort responding (C/IER) in
survey data using **indirect, response-pattern indices** — transparent
statistics computed from the item responses, the scale key and the
administration order. Every number traces to a paper.

Four verbs, in this order:

| verb                 | question it answers             |
|----------------------|---------------------------------|
| `cier_prepare()`     | what can this data support?     |
| `cier_score()`       | how did each respondent answer? |
| `cier_find_cutoff()` | where would each rule cut?      |
| `cier_flag()`        | who does one rule remove?       |

Scoring and cutting are separate decisions taken by separate functions.
Nothing is flagged until you name a rule.

## Installation

`cier` is not yet on CRAN. Install the development version from GitHub:

``` r
# pak is the current r-lib installer:
# install.packages("pak")
pak::pak("mdsteiner/cier")
```

The suggested packages are needed only for the optional generator
(`EFAtools`), the adjusted-boxplot cutoff (`robustbase`) and the parity
tests (`careless`, `mokken`, `PerFit`, `psych`, `responsePatterns`):

``` r
pak::pak("mdsteiner/cier", dependencies = TRUE)
```

## Quick start

Pass **only the item columns**. An ID, label, or free-text column makes
the matrix non-numeric — or, if numeric, silently corrupts every index.
`items` is one row per response column, aligned to it.

``` r
library(cier)

resp <- bfi_careless[, 1:44]
nm   <- names(resp)

items <- data.frame(
  scale         = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
  reverse_keyed = grepl("_R$", nm),
  max           = 5L
)

d <- cier_prepare(resp, items)
d
#> ── cier_data ───────────────────────────────────────────────────────────────────
#> Indices this data can support: 12 of 14, over 394 respondents x 44 items.
#>   cier_total_time            no -- needs completion times (seconds = NULL)
#>   cier_page_time             no -- needs page times (page_seconds = NULL)
#> 
#> Cutoff rules over the whole instrument (index x selector): 90 cells over 12 indices.
#>   27 eligible, 0 ruled out, 63 undecided.
#>   Undecided: two of the four structural rules read the scores, and nothing has
#>     been scored yet. Score them and hand the values back as `scores`.
#>   Undecided: `conformal`, permanently. Its rule asks whether YOUR calibration
#>     sample attains the level you ask of it, and that sample rides on the
#>     cier_cutoff() spec rather than on the data.
#> 
#> Per scale (245 more cells, over 7 indices x 5 scales): 80 eligible, 0 ruled
#>   out, 165 undecided. Scored with `cier_score(by = "scale")`, each rule is
#>   answered on the scale's own item count and the scale's own scores rather than
#>   the survey's.
#> 
#> Review budgets at n = 394:
#>   share = 0.01, 0.025, 0.05 and 0.1 all resolve; the smallest that resolves is
#>     0.00254 (1 / 394).
#>   Counted on respondents where the cutoff counts finite scores, so an index
#>     that abstains for anybody has fewer -- read this as an upper bound.
#> 
#> The design:
#>   Response options: 5 on every item.
#>   Keying: 28 forward, 16 reverse-keyed, reflected onto the trait direction in
#>     `$keyed`.
#>   Item scales: 5, of which 5 carry two or more items.
#>   Administration order: not recorded -- cier reads the COLUMN order as the
#>     order the items were administered, and cier_longstring,
#>     cier_autocorrelation and cier_lazr score that sequence. Record it with an
#>     integer `order` column on `items`, or in `order` itself, if you have it. If
#>     presentation was randomised and you did not record it, declare `order =
#>     "lost"`: scoring the stored column order then counts runs no respondent
#>     saw.
#>   Layout: interleaving 0.974. Computed for these 5 scales: 0.000 with each
#>     presented as one contiguous block, 1.000 the most any layout of them
#>     attains, and 0.798 under randomisation -- a counterfactual for this design,
#>     which randomised nothing.
#>   Expected share corrupted by a careless span, per scale: 0.420 (EX) to 0.602
#>     (OP), a 1.4-fold spread, under an onset uniform over positions 1..44, up to
#>     the last scored item.
#>   Missing responses: none.
```

`cier_prepare()` runs before any index does. It reports what the data
can support, never a result. The two commonest real-data verdicts are
one argument away: drop `items` and the consistency and person-fit
indices withdraw, and declare `order = "lost"` — presentation
randomised, sequence not exported — and the whole sequence family
withdraws rather than scoring a column order no respondent saw.

Then score, cut and flag:

``` r
scores <- cier_score(d, seed = 1)
cuts   <- cier_find_cutoff(scores)
flags  <- cier_flag(scores, cuts, selector = "percentile", kappa = 2)

table(flags$evidence$status)
#> 
#>      flagged undetermined 
#>           33          361
```

`seed` makes the randomised methods reproducible. It is applied locally,
so your own random stream is left byte-identical, and each method draws
from its own substream — which methods you ask for cannot move another
method’s scores.

Both calls warn about what they could not evaluate, and that is the
point. Every cause is on the records themselves, so you never have to
read it out of a warning:

``` r
unique(as.vector(scores$reason[!is.na(scores$reason)]))
#> [1] "no score for this respondent"      "no synonym pairs clear critical_r"
#> [3] "no antonym pairs clear critical_r"
unique(cuts$cutoffs$reason[!is.na(cuts$cutoffs$reason)])
#> [1] "the cutoff (2.481) is outside the attainable range, 1.23x the attainable maximum of 2.023"
#> [2] "the cutoff (-0.3239) is outside the attainable range, past an attainable minimum of 0"    
#> [3] "the cutoff (2.125) is outside the attainable range, 1.05x the attainable maximum of 2.023"
#> [4] "the cutoff (-0.01191) is outside the attainable range, past an attainable minimum of 0"   
#> [5] "too few finite scores to cut the share tail"                                              
#> [6] "fewer than two finite scores"                                                             
#> [7] "fewer than five finite scores"                                                            
#> [8] "fewer than four finite scores"                                                            
#> [9] "fewer than three finite scores, or all equal"
```

Nobody is *cleared* in the table above because two components are
unresolved for every respondent — an unresolved component leaves a
verdict undetermined and never counts as a pass. Abstention is a return
value, not a zero.

`cier_find_cutoff()` resolves **every rule the data admits**, not a
sensible default, and prints the spread across them beside what each one
promises. On this dataset the seven rules that cut the longest-string
score remove between 18 and 65 of 394 people. Choosing a cutoff is a
ranking decision, not a calibration.

`cier_contaminate()` plants careless responding in a clean matrix with
cell-level truth, and `cier_simulate()` generates both halves from
nothing — for testing a screening decision against data whose answer you
know.

See `vignette("cier")` for the walk-through, including what the battery
costs on a sample containing nobody careless.

## The indices

Fourteen methods, each with its own reference page listing what it
catches, what it misses, and — where it has not been evaluated against
known careless responding — what the package can and cannot say about
it.

| Index | Reads | Suspicious tail | Registered threshold |
|----|----|----|----|
| Longest string | responses, order | upper | half the items |
| Response variability (IRV) | responses | **both** | 5% review budget |
| Autocorrelation | responses, order | upper | 5% review budget |
| Laz.R (transition predictability) | responses, order | upper | 5% review budget |
| Even-odd consistency | keyed responses | upper | 5% review budget |
| Personal reliability (PR / RPR) | keyed responses | upper | 5% review budget |
| Psychometric synonyms | responses | lower | 5% review budget |
| Psychometric antonyms | responses | upper | 5% review budget |
| Mahalanobis distance | responses | upper | chi-square, *p* \< .001 |
| Person-total correlation | responses | lower | 5% review budget |
| Gnormed (person fit) | keyed responses | upper | Monte-Carlo null, α = .05 |
| Ht (person fit) | keyed responses | lower | 5% review budget |
| Total time | seconds | lower | 5% review budget |
| Rapid pages | page seconds | upper | any rapid page |

Which matrix each index reads is a property of the index, not a knob:
the same statistic on the same row gives a different verdict on the
responses as collected and on the keyed ones. `cier_gnormed` and
`cier_ht` run in pure R; no backend is required.

Eleven cutoff rules cut those scores, grouped by **what they promise** —
the published number, a review budget, a robust fence, a visible break,
or a stated error rate. See `?cier_cutoff`.

## What cier will not do

- **It ships no default screening policy.** No recommended battery, no
  recommended rule, no recommended vote threshold. Those are decisions
  and they belong in your methods section.
- **Nothing reports a probability that a respondent is careless.** There
  is no `p_careless` field and no score that may be read as one.
- **A burden is not a verdict.** `cier` tells you how many people each
  rule would remove, how far the rules disagree, and who could not be
  evaluated. Whether removing them improves anything is a question this
  package does not answer.
- **An abstention is a return value, not an error, and never a zero.**
  An index that cannot evaluate a respondent returns `NA` with a reason.
  Read an empty flag set as absent evidence, not as evidence of
  attention.

## Licence

Package code is MIT-licensed. The bundled `bfi_careless` dataset is
redistributed under CC BY 4.0 (Brühlmann et al., 2020); see
`LICENSE.note`.

## References

Brühlmann, F., Petralito, S., Aeschbach, L. F., & Opwis, K. (2020). The
quality of data collected online: An investigation of careless
responding in a crowdsourced sample. *Methods in Psychology*, 2, 100022.

Goldammer, P., Stöckli, P. L., Escher, Y. A., Annen, H., Jonas, K., &
Antonakis, J. (2024) Careless responding detection revisited: Accuracy
of direct and indirect measures. *Behavior Research Methods*, 56,
8422-8449.
