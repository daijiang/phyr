# Marginal effects, effect plots and tables of pglmm() models with other packages

phyr has no function of its own for marginal effects:
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) and
[`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
models work with these packages, with `bayes = FALSE` and
`bayes = TRUE`.

## Details

|  |  |  |
|----|----|----|
| To get | Package | Example |
| Marginal means, contrasts between groups | emmeans | `emmeans(fit, "treatment")` |
| Slopes and comparisons, averaged over the data | marginaleffects | `avg_slopes(fit, variables = "x", re.form = NA)` |
| Curves of predictions, as tables or plots | ggeffects | `ggpredict(fit, "x")` |
| Effect plots | effects | `plot(Effect("x", fit))` |

Without other packages,
[predict()](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md)
gives the same curves, with `re.form = NA`, `type = "response"` and
`interval = "confidence"` (`"credible"` for `bayes = TRUE`), and
[tidy()](https://daijiang.github.io/phyr/reference/tidy.communityPGLMM.md),
[`glance()`](https://generics.r-lib.org/reference/glance.html) and
[augment()](https://daijiang.github.io/phyr/reference/augment.communityPGLMM.md)
work without broom or broom.mixed.

Estimated marginal means and contrasts with
[`emmeans::emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html),
marginal effects and predictions with the marginaleffects package (e.g.
[`marginaleffects::avg_slopes()`](https://rdrr.io/pkg/marginaleffects/man/slopes.html),
[`marginaleffects::predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)),
and effect plots with
[`effects::Effect()`](https://rdrr.io/pkg/effects/man/effect.html) and
[`effects::allEffects()`](https://rdrr.io/pkg/effects/man/effect.html)
work with these models. They use the fixed effects and their covariance
matrix, with the random effects at zero, as for `lme4` models; with
marginaleffects, use `re.form = NA` for predictions without the random
effects (the default, `re.form = NULL`, gives predictions conditional on
the estimated random effects for the levels in the data, but for models
fitted with `bayes = FALSE`, the standard errors and intervals of
marginaleffects have the uncertainty of the fixed effects only, as for
`lme4` and `glmmTMB` models, with a warning: use the intervals of
[`predict()`](https://rdrr.io/r/stats/predict.html), or `bayes = TRUE`).
Degrees of freedom are asymptotic (z tests), as with `glmmTMB()`.

For models fitted with `bayes = TRUE`, emmeans and marginaleffects use
samples of the posterior, as for models of brms and rstanarm, and give
credible intervals without p-values (emmeans: medians and highest
posterior density intervals, which need the coda package;
marginaleffects: with `re.form = NULL`, from the joint posterior of the
fixed and random effects; more than the 1000 samples with e.g.
`nsamp = 4000`; it needs the collapse package). The samples are the same
ones each time. effects uses the posterior means and covariance matrix,
so its intervals are symmetric on the scale of the link function.

marginaleffects accepts only the model classes it knows: until it knows
those of phyr, set
`options(marginaleffects_model_classes = "communityPGLMM")` before using
it with [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md)
models. For zero-inflated models fitted with `bayes = FALSE`, the
standard errors include the uncertainty of the coefficients of zero
inflation (named `zi~x`, as in
[`confint()`](https://rdrr.io/r/stats/confint.html); for hurdle Gamma
models whose zeros are predicted perfectly for some observations
(separation), the standard errors of their predictions, and of averages
and contrasts that include them, are missing), and for ordered beta
models, that of the cutpoints. emmeans (`type = "response"`) gives the
mean `mu` of the beta distribution of ordered beta models, not the mean
of the response with its values of 0 and 1, which marginaleffects,
ggeffects and `predict(type = "response")` give. For ordinal models,
emmeans and effects use the linear predictor (the latent scale of the
cumulative logit model), and marginaleffects and ggeffects the mean
category number, or with `type = "prob"` in marginaleffects (e.g.
`avg_slopes(fit, variables = "x", type = "prob", re.form = NA)`), the
probability of each category. For hurdle Gamma models, emmeans and
effects give the mean of the positive values, and marginaleffects the
mean with the zeros.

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
For models fitted with `bayes = TRUE`,
[`car::Anova()`](https://rdrr.io/pkg/car/man/Anova.html),
[`car::linearHypothesis()`](https://rdrr.io/pkg/car/man/linearHypothesis.html),
[`multcomp::glht()`](https://rdrr.io/pkg/multcomp/man/glht.html) and
[`lmtest::coeftest()`](https://rdrr.io/pkg/lmtest/man/coeftest.html)
also run, but their p-values come from the posterior means and
covariance matrix as if these were maximum likelihood estimates: use
credible intervals (e.g. of `pairs(emmeans::emmeans(fit, "x"))`)
instead. Tests and comparisons that need the likelihood stop.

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
with `type = "random"`, of the joint posterior; `ci_level = NA` gives
the predictions without intervals).
[`ggeffects::ggemmeans()`](https://strengejacke.github.io/ggeffects/reference/ggpredict.html)
(`margin = "marginalmeans"`) works through emmeans. Another covariance
matrix of the fixed effects can be given, as a matrix or a function of
the model, with `vcov` (`type = "fixed"`), with `vcov.` of
[`emmeans::emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html),
and with `vcov` of marginaleffects (for zero-inflated models, with the
coefficients of zero inflation, as `marginaleffects::get_vcov(fit)`),
for models fitted with `bayes = FALSE`.

Tables of the estimates: with
[tidy()](https://daijiang.github.io/phyr/reference/tidy.communityPGLMM.md),
those of gtsummary, and with
[`parameters::model_parameters()`](https://easystats.github.io/parameters/reference/model_parameters.html),
those of modelsummary and
[`sjPlot::tab_model()`](https://strengejacke.github.io/sjPlot/reference/tab_model.html).
The random terms are standard deviations, with credible intervals for
`bayes = TRUE`; `model_parameters(ci_random = TRUE)` adds the profile
likelihood intervals of models fitted with `bayes = FALSE`, which need
several fits. For zero-inflated models, modelsummary needs
`shape = component + term ~ model`, as for `glmmTMB()`.

performance does not know the variances of these models:
[`performance::icc()`](https://easystats.github.io/performance/reference/icc.html)
gives `NA`, and
[`performance::r2()`](https://easystats.github.io/performance/reference/r2.html)
an error. For R2 of these models, use
[`rr2::R2()`](https://rdrr.io/pkg/rr2/man/R2.html).

visreg does not work with these models, and `jtools::effect_plot()`
shows the predictions for the first level of the random terms, not for
the population: use ggeffects.

## See also

[`terms.communityPGLMM()`](https://daijiang.github.io/phyr/reference/pglmm-terms.md),
[`vcov.communityPGLMM()`](https://daijiang.github.io/phyr/reference/vcov.communityPGLMM.md),
[`predict.communityPGLMM()`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md)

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
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
# the fixed effect of shade, without other packages
new <- data.frame(shade = seq(min(dat$shade), max(dat$shade), length.out = 5))
cbind(new, predict(fit, newdata = new, re.form = NA, interval = "confidence"))
#>    shade     Y_hat      lower     upper
#> 1 19.700 0.2559861 -0.3382165 0.8501887
#> 2 36.525 0.6377757  0.1314444 1.1441070
#> 3 53.350 1.0195653  0.5115960 1.5275345
#> 4 70.175 1.4013549  0.8029730 1.9997367
#> 5 87.000 1.7831444  1.0371848 2.5291041

if (requireNamespace("emmeans", quietly = TRUE)) {
  emmeans::emmeans(fit, ~ shade, at = list(shade = range(dat$shade)))
}
#>  shade emmean    SE  df asymp.LCL asymp.UCL
#>   19.7  0.256 0.303 Inf    -0.338      0.85
#>   87.0  1.783 0.381 Inf     1.037      2.53
#> 
#> Confidence level used: 0.95 
if (requireNamespace("ggeffects", quietly = TRUE)) {
  ggeffects::ggpredict(fit, "shade")
}
#> # Predicted values of freq
#> 
#> shade | Predicted |      95% CI
#> -------------------------------
#> 19.70 |      0.26 | -0.34, 0.85
#> 21.20 |      0.29 | -0.29, 0.87
#> 31.90 |      0.53 |  0.01, 1.06
#> 34.70 |      0.60 |  0.08, 1.11
#> 45.10 |      0.83 |  0.34, 1.33
#> 47.20 |      0.88 |  0.38, 1.38
#> 56.60 |      1.09 |  0.57, 1.61
#> 87.00 |      1.78 |  1.04, 2.53
#> 
#> Adjusted for:
#> *   sp = Acer_rubrum
#> * site =       s3293
#> 
#> Not all rows are shown in the output. Use `print(..., n = Inf)` to show
#>   all rows.
```
