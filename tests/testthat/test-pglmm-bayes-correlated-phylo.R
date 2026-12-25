# Correlated random intercepts and slopes with bayes = TRUE: see
# expect_cor_families() in helper-phyr-bayes.R

test_that("bayes = TRUE: correlated intercepts and slopes with all the families and links, and a phylogeny", {
  skip_if_no_rgeneric()
  skip_slow()
  expect_cor_families(phylo = TRUE)
})
