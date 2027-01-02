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
#   nothing, as with call. = FALSE);
# - where colors are supported (phyr_use_color()), the message starts with a
#   colored symbol: a red x (errors), a yellow ! (warnings) or a cyan i
#   (messages); elsewhere, the message is the text only.
#
# Classes of conditions users may want to muffle or catch:
# - phyr_message_hint: hints shown once per session;
# - phyr_message_rows_dropped: rows of the data not used in the fit;
# - phyr_message_obs_term: the observation-level random term (1 | obs) added
#   or dropped;
# - phyr_message_boundary: variances estimated at zero;
# - phyr_warning_species_dropped: species of the phylogeny without data.

phyr_abort <- function(..., class = NULL, call = phyr_call()) {
  stop(errorCondition(phyr_symbol(phyr_msg(...), "x", 31), class = c(class, "phyr_error"), call = call))
}

# check, terms: for the warnings about the fit of a model, what is checked (one of pglmm_check_names) and the
# terms or parameters concerned, for pglmm_diagnose()
phyr_warn <- function(..., class = NULL, call = phyr_call(), check = NULL, terms = NULL) {
  warning(warningCondition(phyr_symbol(phyr_msg(...), "!", 33), class = c(class, "phyr_warning"), call = call,
                           check = check, terms = terms))
}

phyr_inform <- function(..., class = NULL) {
  cnd <- structure(list(message = paste0(phyr_symbol(phyr_msg(...), "i", 36), "\n"), call = NULL),
                   class = c(class, "phyr_message", "message", "condition"))
  message(cnd)
}

# the message from its pieces, as stop() and message() paste them (vectors are
# pasted without separators), without the symbols of the conditions of phyr
# whose messages are among the pieces
phyr_msg <- function(...) {
  msg.text <- paste(unlist(lapply(list(...), as.character)), collapse = "")
  if (!grepl("\033[", msg.text, fixed = TRUE, useBytes = TRUE)) return(msg.text)
  gsub("\033\\[3[136]m[x!i]\033\\[39m ", "", msg.text)
}

# text with a symbol in front, in the color of an ANSI code
phyr_symbol <- function(text, symbol, color) {
  if (phyr_use_color()) paste0("\033[", color, "m", symbol, "\033[39m ", text) else text
}

# Are colors used in the conditions? options(phyr.color = TRUE or FALSE), or
# by default where stderr() supports them (phyr_stderr_colors()); not in
# documents (knitr sets the first option, pkgdown the variable IN_PKGDOWN, with
# colors turned on) or with the variable NO_COLOR.
phyr_use_color <- function() {
  choice <- getOption("phyr.color")
  if (isTRUE(choice) || isFALSE(choice)) return(choice)
  if (isTRUE(getOption("knitr.in.progress")) || nzchar(Sys.getenv("IN_PKGDOWN")) ||
      nzchar(Sys.getenv("NO_COLOR"))) return(FALSE)
  # (a problem with the colors must not replace the condition)
  isTRUE(tryCatch(phyr_stderr_colors(), error = function(e) FALSE))
}

# Whether the messages are shown where colors are supported: the number of colors set for the
# package cli, if any (testthat sets it to 1), the console of RStudio, or a terminal
phyr_stderr_colors <- function() {
  n <- getOption("cli.num_colors")
  if (!is.null(n)) return(n > 1)
  if (sink.number("message") != 2) return(FALSE)
  if (.Platform$GUI == "RStudio") {
    return(suppressWarnings(as.integer(Sys.getenv("RSTUDIO_CONSOLE_COLOR", "0"))) > 1)
  }
  if (!isatty(stderr())) return(FALSE)
  if (.Platform$OS.type == "windows") {
    return(nzchar(Sys.getenv("WT_SESSION")) || Sys.getenv("ConEmuANSI") == "ON" || grepl("color|xterm", Sys.getenv("TERM")))
  }
  !Sys.getenv("TERM") %in% c("", "dumb")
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
