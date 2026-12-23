# Independent reference for the person-total correlation in its corrected form, Curran (2016,
# Journal of Experimental Social Psychology, 66, 4-19, Sec. 13): correlation of a person's
# answers with the item means of the *other* persons, on reverse-scored answers (Sec. 16).
#
# Defined for cier: items count if the person and at least one other person answered them;
# fewer than 3 such items give NA, because with two the correlation is always 1 or -1.
#
# keyed: persons x items, reverse-scored. person: row. items: columns of the block.

ref_person_total <- function(keyed, person, items) {
  own <- keyed[person, items]
  others <- colMeans(keyed[-person, items, drop = FALSE], na.rm = TRUE)
  use <- !is.na(own) & !is.nan(others)
  if (sum(use) < 3L || stats::sd(own[use]) == 0 || stats::sd(round(others[use], 10L)) == 0) {
    return(NA_real_)
  }
  stats::cor(own[use], others[use])
}
