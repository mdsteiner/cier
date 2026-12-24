# Independent reference for longstring: the longest run of identical consecutive answers. Johnson
# (2005, Journal of Research in Personality, 39(1), 103-129, p. 114) takes it for each answer
# option, Meade & Craig (2012, Psychological Methods, 17(3), 437-455, p. 442) over all of them,
# as here. As in base::rle(), a missing answer ends a run and is a run of length 1 itself.
#
# row: answers of one person in the order shown, at least one.

ref_longstring_row <- function(row) {
  longest <- run <- 1
  for (j in seq_along(row)[-1]) {
    same <- !is.na(row[j]) && !is.na(row[j - 1]) && row[j] == row[j - 1]
    run <- if (same) run + 1 else 1
    longest <- max(longest, run)
  }
  longest
}
