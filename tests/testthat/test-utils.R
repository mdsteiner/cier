test_that("conditions carry their classes and data", {
  error <- expect_error(cier_abort("cier_error_input", "x", data = list(arg = "a")),
                        class = "cier_error_input")
  expect_s3_class(error, "cier_error")
  expect_identical(error$data, list(arg = "a"))
  expect_message(cier_inform("cier_message_x", "x"), class = "cier_message")
})

test_that("with_local_seed() leaves the caller's stream alone", {
  global <- globalenv()
  old <- global[[".Random.seed"]]
  on.exit(if (!is.null(old)) global[[".Random.seed"]] <- old)

  set.seed(7)
  expected <- runif(3)
  before <- global[[".Random.seed"]]
  expect_identical(with_local_seed(7, function() runif(3)), expected)
  expect_identical(global[[".Random.seed"]], before)

  rm(".Random.seed", envir = global)
  with_local_seed(7, function() runif(1))
  expect_false(exists(".Random.seed", envir = global, inherits = FALSE))

  set.seed(7)
  expect_identical(with_local_seed(NULL, function() runif(3)), expected)
})

test_that("a seed gives the same numbers under any generator, which is kept", {
  global <- globalenv()
  kind <- RNGkind()
  old <- global[[".Random.seed"]]
  on.exit({
    suppressWarnings(do.call(RNGkind, as.list(kind)))
    if (is.null(old)) rm(".Random.seed", envir = global) else global[[".Random.seed"]] <- old
  })
  draw <- function() list(runif(2), rnorm(2), sample(100, 5))

  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  expected <- with_local_seed(7, draw)
  other <- c("L'Ecuyer-CMRG", "Ahrens-Dieter", "Rounding")
  suppressWarnings(RNGkind(other[1], other[2], other[3]))
  set.seed(1)
  before <- global[[".Random.seed"]]
  expect_identical(with_local_seed(7, draw), expected)
  expect_error(with_local_seed(7, function() stop("failed")), "failed")
  expect_identical(global[[".Random.seed"]], before)
  expect_identical(RNGkind(), other)

  # also without a seed, before the session draws its first number or if somebody removes it
  with_local_seed(7, draw)
  rm(".Random.seed", envir = global)
  expect_identical(RNGkind(), other)
  expect_no_warning(expect_identical(with_local_seed(7, draw), expected))
  expect_error(with_local_seed(7, function() stop("failed")), "failed")
  expect_false(exists(".Random.seed", envir = global, inherits = FALSE))
  expect_identical(RNGkind(), other)
})
