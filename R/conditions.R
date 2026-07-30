# Typed conditions for cier. Each carries a class chain with a parent
# (cier_error / cier_warning / cier_message) so callers catch by parent or
# sub-class; `data` is a named list; formatting goes through cli.
#
# Blame convention: an exported function passes `call = rlang::current_env()`, so a
# validation failure names the function the user actually called; an internal helper
# defaults to `call = rlang::caller_env()`, so it blames whoever called it. (Aliasing
# them the other way round points the error one frame too high, or at a helper the
# reader has never heard of.)

# ---- Internal helpers -------------------------------------------------------

# Class chain: sub-class(es), parent, base classes.
cier_condition_classes <- function(class, kind) {
  parent <- switch(kind,
    error   = "cier_error",
    warning = "cier_warning",
    message = "cier_message"
  )
  base <- switch(kind,
    error   = c("error", "condition"),
    warning = c("warning", "condition"),
    message = c("message", "condition")
  )
  c(unique(c(class, parent)), base)
}

# Guard the shared `class`/`data` arguments. Base-R stop() by design: a typed
# cier condition cannot validate the inputs used to build one.
check_condition_args <- function(class, data) {
  if (!is.character(class) || length(class) == 0L || anyNA(class)) {
    stop("`class` must be a non-empty character vector with no NAs.",
         call. = FALSE)
  }
  if (!is.list(data) || (length(data) > 0L && is.null(names(data)))) {
    stop("`data` must be a (possibly empty) named list.", call. = FALSE)
  }
  invisible(NULL)
}

# Fold cli's `\`-at-end-of-line continuations the way cli folds them when it renders.
# Needed because `conditionMessage()` on a cier condition returns the *raw* header:
# base's `conditionMessage.condition` wins the dispatch (the class chain reaches "error"
# before rlang's "rlang_error"), so anything reading a message programmatically -- a
# tryCatch handler, a log line, `expect_error(regexp=)` -- would otherwise see a literal
# backslash and the source file's indentation. Runs on the template, before cli
# interpolates, so it can never touch a user-supplied value.
fold_continuations <- function(message) {
  if (!is.character(message)) {
    return(message)
  }
  message[] <- gsub("\\\\\r?\n[ \t]*", "", message)      # continuation: drop it whole
  message[] <- gsub("[ \t]*\r?\n[ \t]*", " ", message)   # any other break -> one space
  message
}

# ---- Package-internal API ---------------------------------------------------

#' Abort with a typed cier condition
#'
#' Wraps [cli::cli_abort()] with a class-stable error; callers catch by family
#' (`cier_error`) or sub-class (e.g. `cier_error_input`).
#'
#' @param class Character vector of sub-class(es); parent `cier_error` and the
#'   base condition classes are appended automatically.
#' @param message Character vector, forwarded to [cli::cli_abort()].
#' @param ... Forwarded to [cli::cli_abort()].
#' @param data Optional named list payload attached to the condition.
#' @param call Calling environment for the error trace.
#' @param .envir Environment for `cli` inline-markup interpolation.
#' @return Never returns; raises a condition.
#' @keywords internal
#' @noRd
cier_abort <- function(class, message, ..., data = list(),
                       call = rlang::caller_env(),
                       .envir = rlang::caller_env()) {
  check_condition_args(class, data)
  cli::cli_abort(
    message = fold_continuations(message), ...,
    class = cier_condition_classes(class, "error"),
    data = data, call = call, .envir = .envir
  )
}

#' Warn with a typed cier condition
#'
#' Wraps [cli::cli_warn()] with a class-stable warning (parent `cier_warning`).
#'
#' @inheritParams cier_abort
#' @return Invisibly `NULL`; signals a warning.
#' @keywords internal
#' @noRd
cier_warn <- function(class, message, ..., data = list(),
                      call = rlang::caller_env(),
                      .envir = rlang::caller_env()) {
  check_condition_args(class, data)
  cli::cli_warn(
    message = fold_continuations(message), ...,
    class = cier_condition_classes(class, "warning"),
    data = data, call = call, .envir = .envir
  )
  invisible(NULL)
}

#' Inform with a typed cier condition
#'
#' Wraps [cli::cli_inform()] with a class-stable message (parent `cier_message`).
#'
#' @inheritParams cier_abort
#' @return Invisibly `NULL`; signals a message.
#' @keywords internal
#' @noRd
cier_inform <- function(class, message, ..., data = list(),
                        .envir = rlang::caller_env()) {
  check_condition_args(class, data)
  cli::cli_inform(
    message = fold_continuations(message), ...,
    class = cier_condition_classes(class, "message"),
    data = data, .envir = .envir
  )
  invisible(NULL)
}

#' Re-raise a caught cier error under a different blame
#'
#' Keeps the sub-class chain, the `data` payload and the rendered message; replaces
#' `call` and optionally appends bullets.
#'
#' @param cond A caught cier error.
#' @param call Calling environment the re-raised error should blame.
#' @param body Optional extra cli bullets, already formatted.
#' @return Never returns; raises a condition.
#' @keywords internal
#' @noRd
cier_reraise <- function(cond, call, body = NULL) {
  # rlang::abort, not cier_abort: `cond`'s message and body are ALREADY cli-formatted,
  # and cli_abort would interpolate them a second time -- re-parsing any brace in a user
  # value as a glue template. `use_cli_format` renders them verbatim, and routing back
  # through rlang (rather than stop()) is what keeps the bullets on the console.
  rlang::abort(
    message = c(cond$message, cond$body, body),
    class = cier_condition_classes(
      setdiff(class(cond), c("cier_error", "error", "condition", "rlang_error")),
      "error"
    ),
    data = cond$data, call = call, use_cli_format = TRUE
  )
}

#' Pull the structured payload out of a cier condition
#'
#' Centralises extraction of the named list in a condition's `data` slot.
#'
#' @param cond A condition object.
#' @return The structured payload, or an empty list if absent.
#' @keywords internal
#' @noRd
cier_condition_data <- function(cond) {
  data <- cond$data
  if (is.null(data)) list() else data
}
