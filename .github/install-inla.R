# Installs INLA from its repository for the CI workflows, with retries a minute
# apart: the repository sometimes sends an HTML page instead of its index
# (PACKAGES) to the GitHub runners. If INLA cannot be installed, it says so with
# a warning annotation and sets the step output installed=false; R CMD check
# then runs without forcing the suggested packages, and the tests of
# bayes = TRUE are skipped.
inla_repo <- "https://inla.r-inla-download.org/R/stable"
have_inla <- function() nzchar(system.file(package = "INLA"))
for (i in 1:5) {
  if (have_inla()) break
  if (i > 1) Sys.sleep(60)
  # available.packages() keeps the indexes it read in tempdir(): read them again
  unlink(list.files(tempdir(), "^repos_", full.names = TRUE))
  try(install.packages("INLA", repos = c(INLA = inla_repo, getOption("repos"))))
}
ok <- have_inla()
if (ok) {
  cat("INLA", format(packageVersion("INLA")), "is installed\n")
} else {
  cat("::warning::INLA could not be installed from ", inla_repo,
      ": R CMD check does not force the suggested packages, and the tests of bayes = TRUE are skipped\n",
      sep = "")
}
out <- Sys.getenv("GITHUB_OUTPUT")
if (nzchar(out)) cat("installed=", tolower(ok), "\n", sep = "", file = out, append = TRUE)
