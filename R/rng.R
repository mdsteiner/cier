# Evaluate `fn()` under `seed` and leave the caller's random stream as it was.
# `seed = NULL` draws from the caller's stream.
with_local_seed <- function(seed, fn) {
  if (!is.null(seed)) {
    global <- globalenv()
    saved <- global[[".Random.seed"]]
    on.exit(if (is.null(saved)) {
      rm(".Random.seed", envir = global)
    } else {
      global[[".Random.seed"]] <- saved
    })
    set.seed(seed)
  }
  fn()
}
