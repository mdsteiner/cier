# Independent reference for the elbow of Biemann, Koch-Bayram, Meier-Barthold & Aguinis (2025,
# Organizational Research Methods, 28(4), 543-568, <doi:10.1177/10944281251334778>), as used in
# version 1.1 of their ShinyCR app. They call it the kneedle algorithm; for the algorithm of
# that name see ref-kneedle-satopaa-2011.R.
#
# 1. Sort the scores from high (suspicious) to low and plot them against their position.
# 2. The knee is the point farthest from the straight line through the first and last point, on
#    the side below the line (perpendicular distance, axes not standardised).
# 3. Position of the knee / n = share; critical value = type-7 quantile at 1 - share.
# The app stops there. Flagging scores strictly above the critical value is the reading of
# "a score above the kneedle cutoff" (p. 562).

ref_chord <- function(x) {
  s <- sort(x[!is.na(x)], decreasing = TRUE)
  n <- length(s)
  slope <- (s[n] - s[1]) / (n - 1)
  distance <- vapply(seq_len(n), function(i) {
    (s[1] + slope * (i - 1) - s[i]) / sqrt(1 + slope^2)
  }, numeric(1))
  # If no point lies below the line, both ends are equally far (0) and rounding errors would
  # decide between flagging one score or all: take the one nearest the suspicious end.
  knee <- which(distance > max(distance) - 1e-9)[1]
  list(position = knee, share = knee / n, cutoff = ref_quantile7(s, 1 - knee / n))
}

# Hyndman & Fan (1996), definition 7.
ref_quantile7 <- function(x, p) {
  x <- sort(x)
  h <- (length(x) - 1) * p + 1
  below <- floor(h)
  above <- min(below + 1, length(x))
  x[below] + (h - below) * (x[above] - x[below])
}
