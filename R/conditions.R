# Conditions carry a class (`cier_error_*` or `cier_message_*`, plus the parent class)
# and a `data` payload; tests match the class, not the wording. Exported
# functions pass `call = rlang::current_env()`, so an error names the function the user called.

cier_abort <- function(class, message, data = list(), call = rlang::caller_env(),
                       .envir = rlang::caller_env()) {
  cli::cli_abort(message, class = c(class, "cier_error"), data = data, call = call,
                 .envir = .envir)
}

cier_inform <- function(class, message, data = list(), .envir = rlang::caller_env()) {
  cli::cli_inform(message, class = c(class, "cier_message"), data = data, .envir = .envir)
}

# Bullets for a message whose caller has the reasons in `why`. Not pasted into it, because cli
# would evaluate braces in the names of rules and own indices.
why_bullets <- function(why) {
  stats::setNames(sprintf("{why[%d]}", seq_along(why)), rep("x", length(why)))
}

# from: the function that returns objects of this class.
check_class <- function(x, class, from, call, arg = rlang::caller_arg(x)) {
  if (!inherits(x, class)) {
    cier_abort("cier_error_input", "{.arg {arg}} must come from {.fn {from}}.",
               data = list(arg = arg), call = call)
  }
}
