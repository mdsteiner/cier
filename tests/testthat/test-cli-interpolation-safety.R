# cli / glue interpolation safety.
#
# User-supplied names (response columns, item ids, pass labels, screen method ids/control keys)
# flow into cli error messages and may carry literal braces or glue-like tokens -- "score_{q1}",
# "x{1+1}", even "z{options(...)}". cier interpolates them through the nested {.val {var}} /
# {.code {var}} form, so cli treats the value as LITERAL DATA, never re-parsed as a glue template.
# These guards pin that contract end to end: a clean typed cier_error_input, the token verbatim,
# and decisively no execution of an injected expression. A regression to direct interpolation
# (paste()-ing a user name into a template) would surface as a glue eval error or executed side
# effect instead of the expected validation error.

cnd_text <- function(e) gsub("[[:space:]]+", " ", rlang::cnd_message(e))

# Force `expr` lazily inside tryCatch: expect a typed input error whose message reproduces `token`
# verbatim -- proof the braces were data, not an evaluated template.
expect_literal_token <- function(expr, token, info = token) {
  err <- tryCatch(suppressMessages(suppressWarnings(expr)), error = function(e) e)
  expect_s3_class(err, "cier_error_input")
  seen <- if (inherits(err, "condition")) cnd_text(err) else "(no error raised)"
  expect_true(grepl(token, seen, fixed = TRUE), info = paste0(info, " :: ", seen))
}

# ---- payload validators (check_responses / items / pass) --------------------

test_that("a non-numeric column name with glue braces is rendered literally", {
  df <- data.frame(a = 1:5, b = 1:5, z = letters[1:5], stringsAsFactors = FALSE)
  names(df)[3] <- "score_{q1}"
  expect_literal_token(check_responses(df), "score_{q1}")
  # The literal name is also preserved in the structured payload, unmangled.
  err <- tryCatch(check_responses(df), error = function(e) e)
  expect_identical(err$data$observed, "score_{q1}")
})

test_that("a brace name that would be a valid glue expression is not evaluated", {
  # `{1+1}` is a syntactically valid glue expression; if cier re-parsed the value
  # it would interpolate to "2" (or error). It must appear verbatim instead.
  df <- data.frame(q1 = 1:5, bad = letters[1:5], stringsAsFactors = FALSE)
  names(df)[2] <- "x{1+1}"
  expect_literal_token(check_responses(df), "x{1+1}")
})
