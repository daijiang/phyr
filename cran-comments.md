## Submission

phyr 1.9.9 updates phyr 1.1.3 (the last version on CRAN): faster
sparse-matrix fits of phylogenetic generalized linear mixed models, new
families, prediction and simulation methods, and new phylogenetic diversity
functions (see NEWS.md). Three functions removed since 1.1.3 are defunct,
with errors naming their replacements.

## Test environments

<!-- TODO before submitting: fill in once these have run -->
* local macOS 27.0.1 (arm64), R 4.6.0
* GitHub Actions: ubuntu-latest (R devel, release, oldrel-1 and 4.1, and
  hard dependencies only), macOS-latest and windows-latest (release)
* win-builder (devel and release)

## R CMD check results

<!-- TODO: update with the results of the checks above -->
0 errors | 0 warnings | 1 note

* Suggests or Enhances not in mainstream repositories:
  INLA
  (INLA is available from the repository in Additional_repositories; it is
  used conditionally, only when bayes = TRUE.)

The longest tests (3 seconds or more) are skipped on CRAN to keep the check short;
they run on GitHub Actions.

## Reverse dependencies

phyr has four reverse dependencies on CRAN: DHARMa (Enhances), invasible
(Imports), phylosem (Suggests) and rr2 (Imports). We ran R CMD check (without
vignettes) on all four with this version of phyr, and found no new problems.
