
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# cier

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/mdsteiner/cier/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mdsteiner/cier/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/mdsteiner/cier/graph/badge.svg)](https://app.codecov.io/gh/mdsteiner/cier)
<!-- badges: end -->

`cier` screens survey data for careless and insufficient effort
responding (C/IER). It computes indices from the response patterns and
response times, flags scores beyond a cut-off, and shows what changes
when the flagged answers are removed. The package is in development.

## Installation

``` r
# install.packages("pak")
pak::pak("mdsteiner/cier")
```

This needs R 4.6 or later and a compiler:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, the
Xcode command line tools on macOS.

## Example

``` r
library(cier)
bfi <- bfi_careless[, 1:44]
# v_BFI_OP9_R is not reverse-keyed, despite its name (see ?bfi_careless)
reversed <- setdiff(grep("_R$", names(bfi), value = TRUE), "v_BFI_OP9_R")
x <- cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
#> ℹ Scales read from the item names: v_BFI_EX (8), v_BFI_AG (9), v_BFI_CON (9),
#>   v_BFI_NEU (8), v_BFI_OP (10). Set `scales` if this is wrong.
#> ℹ 15 items will be reverse-scored. `responses` must be the raw answers, not yet
#>   reverse-scored.
x
#> <cier_data> 394 persons, 44 items, 0 missing answers
#> Scales:   v_BFI_EX (8), v_BFI_AG (9), v_BFI_CON (9), v_BFI_NEU (8), v_BFI_OP (10)
#> Reverse:  15 items
#> Range:    1 to 5, answers from 1 to 5
#> Order:    as in the columns. Person 1 saw v_BFI_EX1, v_BFI_AG1_R, v_BFI_CON1,
#>           v_BFI_NEU1, v_BFI_OP1, ...
#> Seconds:  not stated
#> 
#> Indices that can be computed
#>   person: longstring, irv, lazr, rpr, person_total
#>   scale:  longstring, irv, lazr, person_total
#>   third:  longstring, irv, lazr, rpr, person_total
#>           (rpr only in thirds with 2 items of each of 3 scales)
#> 
#> Not computed
#>   time: times not stated (`seconds`)
#>   rpr per scale: not defined within one scale
s <- cier_score(x, seed = 1)
k <- cier_find_cutoff(s, list(share = cut_share(), convention = cut_convention()))
f <- cier_flag(k)
f
#> <cier_flags> 394 persons
#>        rule         score evaluated flagged nominal realised
#>       share invariability       394      18    2.5%     4.6%
#>       share inconsistency       377      10    2.5%     2.7%
#>       share           any       394      28             7.1%
#>  convention    longstring       394      25             6.3%
#>  convention           rpr       377      86            22.8%
#>  convention  person_total       377      40            10.6%
#>  convention           any       394     121            30.7%
#> 
#> Flags are in $flags; NA means not evaluated, not inconspicuous.
# After a look at the answers of the flagged persons, see ?cier_flag
d <- cier_act(f, rule = "share")
d
#> <cier_action> exclude, rule: share
#>   28 of 394 persons excluded
#> 
#> The remaining answers are in $data; $kept selects the same persons in your data.
cier_sensitivity(d, statistic = c("mean", "alpha"), seed = 1)
#> <cier_sensitivity>
#> 
#> share: 28 of 394 persons excluded
#>  statistic        of all_data cleaned difference random_95 rank
#>       mean  v_BFI_EX    2.986   2.980     -0.006     0.021  574
#>       mean  v_BFI_AG    3.586   3.631      0.044     0.019    1
#>       mean v_BFI_CON    3.646   3.699      0.052     0.020    1
#>       mean v_BFI_NEU    2.881   2.871     -0.010     0.022  374
#>       mean  v_BFI_OP    3.484   3.520      0.036     0.017    1
#>      alpha  v_BFI_EX    0.817   0.827      0.010     0.009   45
#>      alpha  v_BFI_AG    0.828   0.829      0.002     0.007  690
#>      alpha v_BFI_CON    0.844   0.845      0.001     0.006  843
#>      alpha v_BFI_NEU    0.850   0.859      0.009     0.007   20
#>      alpha  v_BFI_OP    0.784   0.781     -0.003     0.009  543
#> 
#> rank: place of the difference among 999 random removals of as many persons (1 = largest
#> of 1000). A small rank says that the result changed more than by chance, not that it improved.
```

The conventional cut-offs flag 31% of the persons here, but they also
flag careful persons: in simulated samples, 30% of them with 24 items,
17% with 42 and 7% with 72. `?cut_rules` compares the rules and helps to
choose one.

## Licence

The code is under the MIT licence. The dataset `bfi_careless` (Brühlmann
et al., 2020, <https://doi.org/10.1016/j.metip.2020.100022>) is under CC
BY 4.0; see `LICENSE.note`.
