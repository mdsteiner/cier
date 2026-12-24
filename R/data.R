#' Big Five responses with two attention checks
#'
#' Answers of 394 crowdsourced respondents to the 44 items of the Big Five Inventory, with two
#' attention checks, from \bibcitet{bruhlmann2020}. A trimmed copy; no value was changed.
#'
#' @format A data frame with 394 rows and 46 columns:
#' * `v_BFI_<scale><number>`: 44 items (1 to 5) of the scales `EX`, `AG`, `CON`, `NEU` and
#'   `OP`. The ending `_R` marks reverse-keyed items.
#' * `v_Bogus_Item`: agreement with "did not read this statement", from 1 (disagree strongly) to 5.
#'   The authors count 3 and higher as failed (92 persons).
#' * `v_IRI`: item that was to be left blank as instructed. 0 is blank, 1 to 7 failed (96 persons).
#'
#' @details
#' Do not reverse-score `v_BFI_OP9_R`, despite its name: the authors' script undoes it ("wrong
#' item"), and reverse-scored it correlates negatively with the other openness items (-.29).
#'
#' @source <https://osf.io/9vjur/>, licence CC BY 4.0.
#' @references \bibshow{*}
"bfi_careless"
