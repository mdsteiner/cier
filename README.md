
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

The package is in development. It shows which indices the data allow and
computes them per person, scale or third of the questionnaire; it does
not set cut-offs.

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
cier_score(x, seed = 1)
#> <cier_score> 394 persons
#>              suspicious scored   min median   max
#> longstring         high    394  1.00   4.00 44.00
#> irv                 low    394  0.00   1.08  1.97
#> lazr               high    394  0.26   0.39  1.00
#> rpr                 low    377 -1.00   0.82  1.00
#> person_total        low    377 -0.52   0.42  0.87
#> 
#> Not scored
#>   rpr: zero variance (17)
#>   person_total: zero variance (17)
#> 
#> Scores are in $scores, reasons for missing scores in $reasons.
```

## Licence

The code is under the MIT licence. The dataset `bfi_careless` (Brühlmann
et al., 2020, <https://doi.org/10.1016/j.metip.2020.100022>) is under CC
BY 4.0; see `LICENSE.note`.
