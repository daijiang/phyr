# the messages of common mistakes, in full

    Code
      pglmm(y ~ x + (1 | sp__), d2, cov_ranef = list(sp = phy))
    Condition
      Error in `pglmm()`:
      ! 10 of the 10 levels of sp are not in the phylogeny of cov_ranef$sp: Genus sp6, Genus sp4, Genus sp9, Genus sp8, Genus sp2, ...
      10 of them differ from a tip label only in spaces vs underscores, capitalization or white space (e.g. "Genus sp6" vs "Genus_sp6").
      Drop these rows from the data, or give a phylogeny that has them.

---

    Code
      pglmm(y ~ x + (1 | sp__), d)
    Condition
      Error in `pglmm()`:
      ! The phylogenetic term(s) of sp (sp__) need a phylogeny or a covariance matrix named sp in cov_ranef, e.g. cov_ranef = list(sp = tree); cov_ranef is empty.

---

    Code
      pglmm(y ~ x + (1 | sp__), d, cov_ranef = list(sp = unname(ape::vcv(phy))))
    Condition
      Error in `pglmm()`:
      ! The covariance matrix cov_ranef$sp has no row and column names: name them by the levels of sp (rownames(V) <- colnames(V) <- the levels).

---

    Code
      pglmm(x ~ 1 + (1 | sp__), d, family = "binomial", cov_ranef = list(sp = phy))
    Condition
      Error in `pglmm()`:
      ! The response of binomial models should be 0 or 1, cbind(successes, failures), or proportions with the numbers of trials as weights.

---

    Code
      pglmm(y ~ x + (1 | sp__), d[0, ], cov_ranef = list(sp = phy))
    Condition
      Error in `pglmm()`:
      ! `data` has no rows.

