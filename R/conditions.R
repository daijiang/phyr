# Conditions of phyr ----
#
# Errors, warnings and messages are signalled with phyr_abort(), phyr_warn()
# and phyr_inform() (in place of stop(), warning() and message()):
# - the message is the pieces pasted together, as with stop();
# - the condition has the class phyr_error, phyr_warning or phyr_message, and
#   a more specific class when given (e.g. phyr_message_hint), so that it can
#   be caught or muffled with tryCatch() or withCallingHandlers();
# - errors and warnings name the phyr function the user called (e.g.
#   "Error in pglmm() :"), not the internal function where the check is (or
#   nothing, as with call. = FALSE).
#
# Classes of conditions users may want to muffle or catch:
# - phyr_message_hint: hints shown once per session;
# - phyr_message_rows_dropped: rows of the data not used in the fit;
# - phyr_message_obs_term: the observation-level random term (1 | obs) added
#   or dropped;
# - phyr_message_boundary: variances estimated at zero;
# - phyr_warning_species_dropped: species of the phylogeny without data.

phyr_abort <- function(..., class = NULL, call = phyr_call()) {
  stop(errorCondition(phyr_msg(...), class = c(class, "phyr_error"), call = call))
}

phyr_warn <- function(..., class = NULL, call = phyr_call()) {
  warning(warningCondition(phyr_msg(...), class = c(class, "phyr_warning"), call = call))
}

phyr_inform <- function(..., class = NULL) {
  cnd <- structure(list(message = paste0(phyr_msg(...), "\n"), call = NULL),
                   class = c(class, "phyr_message", "message", "condition"))
  message(cnd)
}

# the message from its pieces, as stop() and message() paste them (vectors are
# pasted without separators)
phyr_msg <- function(...) {
  paste(unlist(lapply(list(...), as.character)), collapse = "")
}

# The call shown with errors and warnings: the outermost function of phyr on
# the stack that the user can call (exported functions and S3 methods, e.g.
# pglmm() or summary()), without its arguments; NULL if none
phyr_call <- function() {
  ns <- topenv(environment(phyr_call))
  internal <- .phyr_state$internal.fns
  if (is.null(internal)) {
    internal <- setdiff(ls(ns, all.names = TRUE), getNamespaceExports(ns))
    assign("internal.fns", internal, envir = .phyr_state)
  }
  calls <- sys.calls()
  for (i in seq_along(calls)) {
    fn <- calls[[i]][[1]]
    if (is.call(fn) && length(fn) == 3 && as.character(fn[[1]]) %in% c("::", ":::")) fn <- fn[[3]]
    if (!is.symbol(fn)) next
    name <- as.character(fn)
    if (name %in% internal || !identical(environment(sys.function(i)), ns)) next
    return(as.call(list(as.name(name))))
  }
  NULL
}
