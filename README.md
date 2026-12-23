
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
responding (C/IER) with indices computed from the response patterns and
response times, cut-offs for these indices, and flags.

The package is in development. It shows which indices the data allow,
computes them per person, scale or third of the questionnaire, and flags
the scores beyond the cut-offs of the rules you choose.

## Installation

``` r
# install.packages("pak")
pak::pak("mdsteiner/cier")
```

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
s <- cier_score(x, seed = 1)
k <- cier_find_cutoff(s, list(share = cut_share(), convention = cut_convention()))
cier_flag(k)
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
```

## Licence

The code is under the MIT licence. The dataset `bfi_careless` (Brühlmann
et al., 2020, <https://doi.org/10.1016/j.metip.2020.100022>) is under CC
BY 4.0; see `LICENSE.note`.
