#' Big Five responses with two attention checks
#'
#' Answers of 394 crowdsourced respondents to the 44 items of the Big Five Inventory, with two
#' attention checks, from \bibcitet{bruhlmann2020}. A trimmed copy; no value was changed.
#'
#' @format A data frame with 394 rows and 46 columns:
#' * `v_BFI_<scale><number>`: 44 items (1 to 5) of the scales `EX`, `AG`, `CON`, `NEU` and
#'   `OP`. The ending `_R` marks reverse-keyed items.
#' * `v_Bogus_Item`: bogus item (1 to 5) with an obviously correct answer.
#' * `v_IRI`: instructed-response item (0 to 7).
#'
#' @details
#' Do not reverse-score `v_BFI_OP9_R`, despite its name: the authors' analysis script undoes it
#' ("wrong item"), and reverse-scored it correlates negatively with the other openness items
#' (-.29).
#'
#' @source <https://osf.io/9vjur/>, licence CC BY 4.0.
#' @references \bibshow{*}
"bfi_careless"
