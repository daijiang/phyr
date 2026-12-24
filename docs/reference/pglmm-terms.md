# Terms and model matrix of the fixed effects of a PGLMM

[`terms()`](https://rdrr.io/r/stats/terms.html) gives the terms object
of the fixed effects of a model fitted by
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md),
and [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) its
design matrix of the fixed effects. They are used, with
[vcov()](https://daijiang.github.io/phyr/reference/vcov.communityPGLMM.md)
and [fixef()](https://daijiang.github.io/phyr/reference/fixef.md), by
packages such as emmeans, marginaleffects and effects, which work with
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) models
(see Details).

## Usage

``` r
# S3 method for class 'communityPGLMM'
terms(x, fixed.only = TRUE, ...)

# S3 method for class 'communityPGLMM'
model.matrix(object, ...)
```

## Arguments

- x, object:

  A model fitted by
  [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) or
  [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md).

- fixed.only:

  Only `TRUE` (the fixed effects) is available.

- ...:

  Ignored.

## Value

[`terms()`](https://rdrr.io/r/stats/terms.html): a terms object;
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html): the
design matrix of the fixed effects, with one row per observation used in
the fit.

## Details

Estimated marginal means and contrasts with
[`emmeans::emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html),
marginal effects and predictions with the marginaleffects package (e.g.
[`marginaleffects::avg_slopes()`](https://rdrr.io/pkg/marginaleffects/man/slopes.html),
[`marginaleffects::predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)),
and effect plots with
[`effects::Effect()`](https://rdrr.io/pkg/effects/man/effect.html) and
[`effects::allEffects()`](https://rdrr.io/pkg/effects/man/effect.html)
work with models fitted with `bayes = FALSE`. They use the fixed effects
and their covariance matrix, with the random effects at zero, as for
`lme4` models; with marginaleffects, use `re.form = NA` for predictions
without the random effects (the default, `re.form = NULL`, gives
predictions conditional on the estimated random effects for the levels
in the data). Degrees of freedom are asymptotic (z tests), as with
`glmmTMB()`.

marginaleffects accepts only the model classes it knows: until it knows
those of phyr, set
`options(marginaleffects_model_classes = "communityPGLMM")` before using
it with [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
models.

Other packages that work with these models, through
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`terms()`](https://rdrr.io/r/stats/terms.html),
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`nobs()`](https://rdrr.io/r/stats/nobs.html) and
[`update()`](https://rdrr.io/r/stats/update.html): Wald tests of the
terms with [`car::Anova()`](https://rdrr.io/pkg/car/man/Anova.html) and
of linear hypotheses with
[`car::linearHypothesis()`](https://rdrr.io/pkg/car/man/linearHypothesis.html);
multiple comparisons with
[`multcomp::glht()`](https://rdrr.io/pkg/multcomp/man/glht.html);
likelihood ratio tests with
[`lmtest::lrtest()`](https://rdrr.io/pkg/lmtest/man/lrtest.html); model
selection and averaging with
[`MuMIn::dredge()`](https://rdrr.io/pkg/MuMIn/man/dredge.html) (with
`options(na.action = "na.fail")`),
[`MuMIn::model.sel()`](https://rdrr.io/pkg/MuMIn/man/model.sel.html) and
[`MuMIn::model.avg()`](https://rdrr.io/pkg/MuMIn/man/model.avg.html),
which keep the random terms of the global model in all the submodels.

Plots and tables of predictions with ggeffects:
[`ggeffects::ggpredict()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
and
[`ggeffects::predict_response()`](https://strengejacke.github.io/ggeffects/reference/predict_response.html)
(with its default `margin = "mean_reference"`) use
[`predict()`](https://rdrr.io/r/stats/predict.html) (phyr has a method
for the ggeffects generic `get_predictions()`, and for the insight
generics `find_formula()`, `get_data()` and `model_info()` that
ggeffects uses to find the random terms, as insight and ggeffects have
for `glmmTMB()` models). With `type = "fixed"` (the default), the
predictions are those of the fixed effects (`re.form = NA`), with
confidence intervals from their covariance matrix, on the scale of the
response; for zero-inflated models, they are the conditional mean, and
with `type = "zero_inflated"`, the mean times \\1 - zi\\. ggeffects
gives the grouping variables of the random terms that are not in `terms`
a typical level, which it lists under "Adjusted for" (it sets them to
`NA`, the population level, only for the model classes that it knows):
with `type = "fixed"`, these levels are not used. With `type = "random"`
(or `"zero_inflated_random"`), the predictions are conditional on the
random effects of the levels of the grid: those given in `terms` (e.g.
`ggpredict(fit, c("x", "sp [sp1, sp2]"), type = "random")`), and the
typical levels of the other grouping variables.
`interval = "prediction"` adds the residual variance of gaussian models.
Models fitted with `bayes = TRUE` get credible intervals, from samples
of the posterior (see
[`predict.communityPGLMM()`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md);
with `type = "random"`, of the joint posterior, which takes a few
seconds or more; `ci_level = NA` gives the predictions without
intervals).
[`ggeffects::ggemmeans()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
(`margin = "marginalmeans"`) works through emmeans.

performance does not know these models:
[`performance::r2()`](https://easystats.github.io/performance/reference/r2.html)
and
[`performance::icc()`](https://easystats.github.io/performance/reference/icc.html)
do not give the values of mixed models. For R2 of these models, use
[`rr2::R2()`](https://rdrr.io/pkg/rr2/man/R2.html).

## Examples

``` r
# community data: abundance of each species at each site
dat <- data.frame(
  site = rep(rownames(comm_a), times = ncol(comm_a)),
  sp = rep(colnames(comm_a), each = nrow(comm_a)),
  freq = unlist(comm_a, use.names = FALSE)
)
dat$shade <- envi$shade[match(dat$site, envi$site)]
phy <- ape::keep.tip(phylotree, unique(dat$sp))
fit <- pglmm(freq ~ shade + (1 | sp__) + (1 | site),
  data = dat, cov_ranef = list(sp = phy)
)
#> boundary (singular) fit: the variances of 1|sp, 1|site are (close to) zero; see ?pglmm_is_singular
terms(fit)
#> freq ~ shade
#> attr(,"variables")
#> list(freq, shade)
#> attr(,"factors")
#>       shade
#> freq      0
#> shade     1
#> attr(,"term.labels")
#> [1] "shade"
#> attr(,"order")
#> [1] 1
#> attr(,"intercept")
#> [1] 1
#> attr(,"response")
#> [1] 1
#> attr(,".Environment")
#> <environment: 0x74f218b348>
#> attr(,"predvars")
#> list(freq, shade)
#> attr(,"dataClasses")
#>      freq     shade 
#> "numeric" "numeric" 
head(model.matrix(fit))
#>   (Intercept) shade
#> 1           1  20.9
#> 2           1  45.1
#> 3           1  58.9
#> 4           1  19.7
#> 5           1  56.6
#> 6           1  87.0
```
