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
