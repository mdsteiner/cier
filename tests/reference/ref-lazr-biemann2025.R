# Independent reference for Laz.R (Biemann, Koch-Bayram, Meier-Barthold & Aguinis, 2025,
# Organizational Research Methods, 28(4), 543-568, <doi:10.1177/10944281251334778>), Eq. 3. For
# the answers r_1, ..., r_N of a person in the order shown:
#   T[i, j] = #{t in 1:(N-1) : r_t = i and r_{t+1} = j}
#   P[i, j] = T[i, j] / sum_j' T[i, j']   (rows whose total is zero stay zero)
#   Laz.R   = sum(P * T) / n_trans        (elementwise product)
#
# Defined for cier: a transition counts only if both answers are there, also in n_trans. Fewer
# than two transitions give NA, because with one the value is always 1.

ref_lazr_row <- function(row) {
  from <- row[-length(row)]
  to <- row[-1]
  valid <- !is.na(from) & !is.na(to)
  n_trans <- sum(valid)
  if (n_trans < 2L) {
    return(NA_real_)
  }
  # Answers the person did not give would only add rows and columns of zeros.
  anchors <- sort(unique(c(from[valid], to[valid])))
  transitions <- matrix(0, length(anchors), length(anchors))
  for (t in which(valid)) {
    i <- match(from[t], anchors)
    j <- match(to[t], anchors)
    transitions[i, j] <- transitions[i, j] + 1
  }
  value <- 0
  for (i in seq_along(anchors)) {
    total <- sum(transitions[i, ])
    if (total > 0) {
      value <- value + sum(transitions[i, ] / total * transitions[i, ])
    }
  }
  value / n_trans
}

# John's worked example (Eq. 4): 50 answers "1-2-3-4-3-2-1-2...1-2", that is 8 times the 6 answers
# below and then 1, 2. T_12 = 9 and T_21 = T_23 = T_32 = T_34 = T_43 = 8, so Laz.R = 33 / 49.
ref_lazr_john_sequence <- function() {
  rep_len(c(1L, 2L, 3L, 4L, 3L, 2L), 50L)
}
