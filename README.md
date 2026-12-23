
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
response times.

The package is in development. It currently prepares data and shows
which indices the data allow; it does not compute them yet.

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
cier_prepare(bfi, reverse = reversed, range = c(1, 5), order = "columns")
#> ℹ Scales read from the item names: v_BFI_EX (8), v_BFI_AG (9), v_BFI_CON (9),
#>   v_BFI_NEU (8), v_BFI_OP (10). Set `scales` if this is wrong.
#> ℹ 15 items will be reverse-scored. `responses` must be the raw answers, not yet
#>   reverse-scored.
#> <cier_data> 394 persons, 44 items, 0 missing answers
#> Scales:   v_BFI_EX (8), v_BFI_AG (9), v_BFI_CON (9), v_BFI_NEU (8), v_BFI_OP (10)
#> Reverse:  15 items
#> Range:    1 to 5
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
```

## Licence

The code is under the MIT licence. The dataset `bfi_careless` (Brühlmann
et al., 2020, <https://doi.org/10.1016/j.metip.2020.100022>) is under CC
BY 4.0; see `LICENSE.note`.
