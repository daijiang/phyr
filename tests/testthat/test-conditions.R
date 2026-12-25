# Conditions of phyr (R/conditions.R): the colored symbols in front of the messages

signalled <- function(expr) tryCatch(expr, condition = function(cnd) cnd)

test_that("options(phyr.color = ) turns the colored symbols on and off", {
  old_options <- options(phyr.color = TRUE)
  on.exit(options(old_options))
  error <- signalled(phyr_abort("a ", 1:2, class = "phyr_error_test"))
  expect_identical(conditionMessage(error), "\033[31mx\033[39m a 12")
  expect_s3_class(error, c("phyr_error_test", "phyr_error"), exact = FALSE)
  warned <- signalled(phyr_warn("b"))
  expect_identical(conditionMessage(warned), "\033[33m!\033[39m b")
  expect_s3_class(warned, "phyr_warning")
  informed <- signalled(phyr_inform("c"))
  expect_identical(conditionMessage(informed), "\033[36mi\033[39m c\n")
  expect_s3_class(informed, "phyr_message")
  # (a message with that of another condition of phyr: one symbol)
  expect_identical(conditionMessage(signalled(phyr_warn("failed: ", conditionMessage(error)))),
                   "\033[33m!\033[39m failed: a 12")

  options(phyr.color = FALSE)
  expect_identical(conditionMessage(signalled(phyr_abort("a ", 1:2))), "a 12")
  expect_identical(conditionMessage(signalled(phyr_warn("b"))), "b")
  expect_identical(conditionMessage(signalled(phyr_inform("c"))), "c\n")
})

test_that("by default, colors are used only where they are supported", {
  skip_if_not_installed("cli")
  old_options <- options(phyr.color = NULL, cli.num_colors = 256L, knitr.in.progress = NULL)
  variables <- c("NO_COLOR", "IN_PKGDOWN")
  old_variables <- Sys.getenv(variables, NA)
  on.exit({
    options(old_options)
    Sys.unsetenv(variables)
    set <- !is.na(old_variables)
    if (any(set)) do.call(Sys.setenv, as.list(old_variables[set]))
  })
  Sys.unsetenv(variables)
  expect_true(phyr_use_color())
  options(cli.num_colors = 1L)
  expect_false(phyr_use_color())
  # (the option is reset before the expectation, for which cli would need knitr)
  options(cli.num_colors = 256L, knitr.in.progress = TRUE)
  in.knitr <- phyr_use_color()
  options(knitr.in.progress = NULL)
  expect_false(in.knitr)
  for (v in variables) {
    do.call(Sys.setenv, stats::setNames(list("true"), v))
    expect_false(phyr_use_color())
    Sys.unsetenv(v)
  }
})
