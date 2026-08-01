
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
survey data using **indirect, response-pattern indices**. It favours a
small, validated set of indices and an auditable flagging layer with a
user-set target flag rate over a large method count – every number
traces to a paper or a trusted package. The core battery follows the
indirect indices evaluated by Goldammer et al. (2024); sequence, timing,
and attention-check indices join it on request.

## The indices

| Index | Function | Construct family | Flags | Default cutoff |
|----|----|----|----|----|
| Longstring | `cier_longstring` | – | long identical runs | half the items |
| Response variability (IRV) | `cier_irv` | – | low variability | 5% percentile |
| Even-odd consistency | `cier_even_odd` | consistency | low consistency | 5% percentile |
| Personal reliability (PR/RPR) | `cier_personal_reliability` | consistency | low reliability | 5% percentile |
| Psychometric synonyms | `cier_psychsyn` | – | low agreement | 5% percentile |
| Psychometric antonyms | `cier_psychant` | – | high agreement | 5% percentile |
| Mahalanobis distance | `cier_mahalanobis` | – | multivariate outlier | chi-square, *p* \< .001 |
| Person-total correlation | `cier_person_total` | – | low correlation | 5% percentile |
| Gnormed (person-fit) | `cier_gnormed` | person-fit | aberrant pattern | Monte-Carlo null, *p* = .05 |
| Ht (person-fit) | `cier_ht` | person-fit | aberrant pattern | 5% percentile |

`cier_gnormed` and `cier_ht` both run in pure R (no backend required);
the suggested `PerFit` and `mokken` packages are used only as the tests’
parity oracles.

Five further indices sit outside that default battery: they read inputs
the response matrix does not carry (timestamps, check keys), or
re-measure a construct the battery already counts. Call any of them
directly, or hand `cier_screen()` the payload and it runs them as full
voting members.

| Index | Function | Joins the screen via | Flags | Default cutoff |
|----|----|----|----|----|
| Autocorrelation | `cier_autocorrelation` | `methods =` | repetitive / periodic answers | 5% percentile |
| Laz.R (Markov predictability) | `cier_lazr` | `methods =` | predictable transitions | 5% percentile |
| Total time | `cier_total_time` | `seconds =` | fast completion | 5% percentile (lower) |
| Page time | `cier_page_time` | `page_seconds =`, `items_per_page =` | pages under 2 s/item | any rapid page |
| Attention checks | `cier_attention` | `checks =`, `pass =` | failed checks | any failed check |

Autocorrelation and Laz.R measure the same construct as longstring and
IRV, so all four share one `straightlining` vote; total and page time
share a `timing` vote; a failed attention check votes on its own.

## Installation

`cier` is not yet on CRAN. Install the development version from GitHub:

``` r
# pak is the current r-lib installer:
# install.packages("pak")
pak::pak("mdsteiner/cier")
```

The suggested `PerFit` and `mokken` packages are needed only to run the
package’s parity tests:

``` r
pak::pak("mdsteiner/cier", dependencies = TRUE)
```

## Quick start

`cier_screen()` runs the whole battery over one response set and prints
a transparent flag table. Pass **only the item columns** — an ID, label,
or free-text column makes the matrix non-numeric (or, if numeric,
silently corrupts every index). The four metadata-using indices need an
`items` frame aligned to the columns; the bundled `bfi_careless` makes
one easy to build from the column names:

``` r
library(cier)

resp <- bfi_careless[, 1:44]
nm   <- names(resp)
items <- data.frame(
  scale         = sub("^v_BFI_([A-Za-z]+)[0-9].*$", "\\1", nm),
  reverse_keyed = grepl("_R$", nm),
  max           = 5L
)

cier_screen(resp, items, seed = 1)
#> ── cier_screen ─────────────────────────────────────────────────────────────────
#> 10 indices on 394 respondents; 8 votes after collapsing shared constructs.
#> 
#> Per-index flags (transparent; not independent votes):
#>   cier_longstring            25 / 394 (6.3%)  [straightlining]
#>   cier_irv                   20 / 394 (5.1%)  [straightlining]
#>   cier_even_odd              37 / 375 (9.9%)  [consistency]
#>   cier_personal_reliability  19 / 377 (5.0%)  [consistency]
#>   cier_psychsyn              -- / 0 (cutoff unresolved)  *
#>   cier_psychant              -- / 0 (cutoff unresolved)  *
#>   cier_mahalanobis           33 / 394 (8.4%)
#>   cier_person_total          19 / 376 (5.1%)
#>   cier_gnormed               60 / 394 (15.2%)
#>   cier_ht                    19 / 377 (5.0%)
#> 
#> Notes:
#>   * cier_psychsyn: no synonym pairs at critical_r = 0.6 (strongest in-tail r = 0.59); see cier_psychsyn_critval()
#>   * cier_psychant: no antonym pairs at critical_r = 0.6 (strongest in-tail r = -0.475); see cier_psychsyn_critval(antonym = TRUE)
#> 
#> Evidence per respondent:
#>   Rule: any -- flagged at >= 1 of the votes able to evaluate them.
#>   Votes able to evaluate: median 6 of 8 (range 3-6).
#>   132 flagged, 262 cleared, 0 partial evidence (not evaluable).
#> 
#> Cross-index agreement (observed vs no-alignment baseline; 6 of 8 votes could evaluate anyone):
#>   flagged by >= 1 vote: 132 / 394 (33.5%); baseline 40.5%
#>   flagged by >= 2 votes: 41 / 394 (10.4%); baseline 7.9%
#>   flagged by >= 3 votes: 16 / 394 (4.1%); baseline 0.8%
#>   flagged by >= 4 votes: 4 / 394 (1.0%); baseline <0.1%
#>   flagged by >= 5 votes: 1 / 394 (0.3%); baseline <0.1%
#>   flagged by >= 6 votes: 0 / 394 (0.0%); baseline <0.1%
#>   Attentive samples overlap above this baseline too, so a gap is not by itself
#>   evidence of careless responding; see ?cier_screen.
#> 
#> Skipped: 0
```

The `cier_psychsyn` / `cier_psychant` rows read `-- / 0`: on the BFI no
item pairs clear the default pairing threshold, so those indices score
no one and abstain. The `*` marks the reason, spelled out under
**Notes** (lower `critical_r`, or see `cier_psychsyn_critval()`, to
surface pairs). A battery-wide `cier_screen(share = )` sweeps the
percentile family’s flag rate in one call.

**Evidence per respondent** is the denominator behind the votes. An
index that abstains contributes `FALSE` to the collapse – the same value
as an index that ran and cleared the respondent – so the screen reports
how many votes could actually evaluate each person. That matters most
for straightliners: the consistency family is a within-person
correlation, undefined when a respondent’s answers have no variance, so
it falls silent on exactly the people it should be loudest about.
`$evidence` and `$status` carry the per-respondent and per-cell detail,
and `cier_screen(rule = "k_of_eligible")` records a respondent with too
few eligible votes as `partial_evidence` rather than cleared.

`seed` fixes the two randomised members (resampled personal reliability
and Gnormed’s Monte-Carlo null) without touching your random stream; a
plain `set.seed()` before the call works too. If you only want the
scores – because your pipeline applies its own cutoff layer –
`cier_screen(resp, items, cutoff = "none")` skips every cutoff, and so
does any single index (`cier_gnormed(resp, items, cutoff = "none")`,
which drops most of that call’s cost).

## Simulating careless responding

Alongside detection, `cier` can **generate** survey data with planted
careless responding – a known pattern, extent, and onset in a known
share of respondents – for power analysis, method comparison, and
recovery tests. `cier_simulate()` is a data generator, not an index: it
has no cutoff and never enters `cier_screen()`, and its output is *not*
evidence of real-world validity (anchor accuracy claims to labelled
data).

``` r
sim <- cier_simulate(
  n          = 120,
  items      = data.frame(scale = rep(c("E", "A", "C"), each = 6L), max = 5L),
  prevalence = 0.2,
  n_checks   = 2L,
  seed       = 2026
)
sim
#> ── cier_simulate ───────────────────────────────────────────────────────────────
#> Respondents: 120 x 18 items (3 scales) -- 24 careless (20.0%).
#> Patterns: alternating 4, diagonal 5, extreme 3, markov 3, midpoint 1, random 3,
#> speeder 4, straightline 1.
#> Extent: 24 full.
#> Timing: $seconds (totals) + $page_seconds (3 pages: 6+6+6 items).
#> Checks: 2 attention checks in $checks (pass sets in $pass).
#> Truth: $truth -- careless, pattern, extent, onset_item, offset_item, speeded,
#> params.
#> Simulated data (power analysis / method comparison / recovery tests), not
#> evidence of real-world validity.
```

Each slot feeds a shipped function directly –
`cier_screen(sim$responses, sim$items)`, `cier_total_time(sim$seconds)`,
`cier_page_time(sim$page_seconds, sim$items_per_page)`, and
`cier_attention(sim$checks, sim$pass)` – scored against the planted
`sim$truth`. See `vignette("simulation")` for a worked study.

## How the flagging works

The detection signal lives in **multi-index agreement**, not any single
index. Indices measuring one construct collapse to **one vote**, never
weighted as independent evidence: even-odd + resampled personal
reliability (internal consistency), and longstring + IRV (response-range
compression – they flag near-identical people, phi = 0.89 on
`bfi_careless`). So the ten indices cast eight votes, and
`cier_screen(vote_group = )` takes your own grouping if you can justify
one. There is no trained classifier in this release.

Four things to keep in mind:

- The percentile cutoff is a **ranking convention**, not a calibrated
  false-positive rate – it flags roughly `share`% of *this* sample by
  construction (more when coarse-scale responses tie at the cutoff), and
  is not Goldammer’s simulated-null Sen95 operating point. (Mahalanobis
  and Gnormed are the exceptions: they reference a calibrated null
  instead.)
- **Vote agreement is a description, not a test.** The screen prints the
  observed share flagged by \>= k votes beside a baseline of “same vote
  rates, unrelated people”, but a gap above that baseline is not
  evidence of careless responding: correlated indices overlap whether or
  not anyone is careless, so a sample with *zero* careless respondents
  runs above the baseline too at the thresholds anyone acts on (table
  below).
- The bundled attention-check labels are a **partial, biased** signal,
  not ground truth – design checks in advance and do not treat them as a
  key.
- **Report results before and after exclusion**, and show the flag rate
  across `share` (for example 0.01, 0.05, 0.10).

### What the default costs on a clean sample

Before excluding anyone, the number to know is how many *attentive*
people the battery flags. Run it on 1000 simulated respondents, none of
whom is careless, and read the percentage flagged at each vote threshold
beside the screen’s own no-alignment baseline:

``` r
clean <- cier_simulate(
  n = 1000, prevalence = 0, seed = 1,
  items = data.frame(scale = rep(c("E", "A", "C", "N"), each = 10L),
                     reverse_keyed = rep(c(FALSE, TRUE), times = 20L), max = 5L)
)
clean_screen <- cier_screen(clean$responses, clean$items, seed = 1)

agree <- head(clean_screen$agreement$agreement, 3L)
cost  <- round(100 * agree$observed, 1)
data.frame(votes = paste0(">= ", agree$k), flagged_pct = cost,
           baseline_pct = round(100 * agree$expected, 1))
#>   votes flagged_pct baseline_pct
#> 1  >= 1        21.6         24.6
#> 2  >= 2         5.1          2.7
#> 3  >= 3         0.7          0.1
```

- **One vote costs 21.6% of a careless-free sample.** Each percentile
  index flags 5% of *any* sample by construction, so the union of the
  battery’s tails reaches a fifth of one. `min_votes = 1` is a tail
  union, not a screen.
- **Two votes cost 5.1%** – roughly one attentive respondent in twenty,
  the same order as a single index’s nominal. This is the threshold the
  vignettes use.
- **Three votes cost 0.7%**, and buy that precision with a steep drop in
  sensitivity.

`vignette("calibration")` regenerates this table, adds the sensitivity /
FPR / PPV side of the trade at known prevalence, and says which cutoffs
are calibrated against a null and which are ranking conventions.

See `vignette("cier")` for the full walk-through.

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
