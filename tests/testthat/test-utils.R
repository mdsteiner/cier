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
