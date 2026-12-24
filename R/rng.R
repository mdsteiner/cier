# Evaluate `fn()` under `seed` and leave the caller's generator and random stream as they were.
# `seed = NULL` draws from the caller's stream.
with_local_seed <- function(seed, fn) {
  if (!is.null(seed)) {
    global <- globalenv()
    saved <- global[[".Random.seed"]]
    kind <- RNGkind()
    on.exit({
      # R warns about some kinds, but the session had this one before.
      suppressWarnings(do.call(RNGkind, as.list(kind)))
      if (is.null(saved)) {
        rm(".Random.seed", envir = global)
      } else {
        global[[".Random.seed"]] <- saved
      }
    })
    # The same numbers whatever generator the session uses, e.g. a parallel worker.
    set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  }
  fn()
}
