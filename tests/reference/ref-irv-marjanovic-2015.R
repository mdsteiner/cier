# Independent reference for the IRV, the sample SD of a person's answers. Formula from Marjanovic,
# Holden, Struthers, Cribbie & Greenglass (2015, Personality and Individual Differences, 84,
# 79-83), p. 80, who call it inter-item standard deviation (ISD):
#   sqrt(sum_j (x_j - mean(x))^2 / (J - 1))
# They use reverse-scored answers to one scale, cier the raw answers. Computed from the answers
# that are there; NA if there are fewer than two.

ref_irv_row <- function(row) {
  present <- row[!is.na(row)]
  n <- length(present)
  if (n < 2L) {
    return(NA_real_)
  }
  sqrt(sum((present - sum(present) / n)^2) / (n - 1))
}
