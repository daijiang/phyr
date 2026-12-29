# The derivatives of pglmm() against those of RTMB

`pglmm()` maximizes likelihoods with analytic gradients. These scripts compare them with the automatic derivatives of the package RTMB, for likelihoods written from the definitions of the models (`tests/testthat/rtmb-reference.R`). `tests/testthat/test-rtmb.R` has a small part of these comparisons, without fits; run the scripts here before a release, or after changes of a family, a type of random term, or a gradient. From this directory, with phyr installed (`PHYR_LIB`: its library, if it is not the default one), each takes less than a minute with six processes (not on Windows):

- `Rscript families.R`: all the derivatives of the log density of each family.
- `Rscript laplace.R`: the Laplace approximation and its gradient for all the families, at points visited by the optimizer.
- `Rscript terms.R`: the gradients over the variances, ranges, rho and the correlations of random slopes, of gaussian and other models; `PRUNE=1 Rscript terms.R` for the pruned nested terms.

`common.R` is sourced by all of them. In the results, `value` is the difference of the log-likelihoods (for `terms.R`, its range over the points, as the scale of the covariates changes the REML likelihood by a constant), `gradient.fit` the largest relative difference of the gradients of the fits, and `gradient.tight` that after a search for the mode of the random effects with a much smaller tolerance.
