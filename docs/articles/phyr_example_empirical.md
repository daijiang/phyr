# pglmm example with empirical data

This vignette will show a complete analysis example for `pglmm` on a
simple empirical dataset. The dataset is taken from [Dinnage
(2009)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0007071).
Here we will demonstrate how to fit a PGLMM, including main phylogenetic
effects, nested phylogenetic effects, as well as including environmental
covariates. First let’s load the dataset and take a look at what we
have. The data is included in `phyr`, so we can just call
`data(oldfield)` to load it.

## Modeling Old Field Plants as a Function of Phylogeny and Disturbance

``` r

library(phyr)
library(ape)
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following object is masked from 'package:ape':
#> 
#>     where
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
data("oldfield")
```

The data is a list with two elements. The first element is a phylogeny
containing 47 species of plants (all herbaceous forbs) that live in old
field habitats in Southern Ontario, Canada. Oldfield habitats typically
are found in areas that were formerly cultivated but are now abandoned.
This is often considered a successional stage between farmland and
secondary forest. These data come from plots that had experienced two
“treatments”: one set of plots had been disturbed by field plowing
within a few years of sampling, whereas the other set had not been
disturbed in this way recently. Let’s have a look at the phylogeny and
data.

``` r

plot(oldfield$phy)
```

![](phyr_example_empirical_files/figure-html/init_plots-1.png)

``` r

head(oldfield$data, 40)
#> # A tibble: 40 × 7
#>    site_orig habitat_type sp            abundance disturbance site          pres
#>        <int> <chr>        <chr>             <int>       <dbl> <chr>        <int>
#>  1         1 undisturbed  Daucus_carota         0           0 1_undisturb…     0
#>  2         6 undisturbed  Daucus_carota         0           0 6_undisturb…     0
#>  3         7 undisturbed  Daucus_carota         0           0 7_undisturb…     0
#>  4         9 undisturbed  Daucus_carota         0           0 9_undisturb…     0
#>  5        10 undisturbed  Daucus_carota         0           0 10_undistur…     0
#>  6        11 undisturbed  Daucus_carota         0           0 11_undistur…     0
#>  7        13 undisturbed  Daucus_carota         1           0 13_undistur…     1
#>  8        15 undisturbed  Daucus_carota         0           0 15_undistur…     0
#>  9        16 undisturbed  Daucus_carota         0           0 16_undistur…     0
#> 10        18 undisturbed  Daucus_carota         0           0 18_undistur…     0
#> # ℹ 30 more rows
```

With these data we are interested in asking whether there is
phylogenetic structure in the distribution of these species, as well as
whether disturbance has any overall effects. To do this we will specify
two different phylogenetic effects in our `pglmm`, which uses a syntax
similar to `lmer` and `glmer` in the `lme4` package for specifying
random effects. We also include site-level random effects to account for
the paired design of the experiment. We will start by modeling just
presence and absence of species (a binomial model). Since phyr 1.5.0,
binomial models are fitted by maximum likelihood with the Laplace
approximation (`method = "Laplace"`, with the same estimates as
[`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html) and
`glmmTMB()`), using the sparse precision matrix of the phylogeny, so
this model takes about a second. This is the full model specification:

``` r

# (0 + disturbance | sp__): random slopes alone, the same as (disturbance | sp__) in pglmm()
mod <- phyr::pglmm(pres ~ disturbance + (1 | sp__) + (1 | site) + 
                     (0 + disturbance | sp__) + (1 | sp__@site), 
                   data = oldfield$data, 
                   cov_ranef = list(sp = oldfield$phy),
                   family = "binomial")
#> boundary (singular) fit: the variances of 1|sp__, 1|site, disturbance|sp__ are (close to) zero; see ?pglmm_is_singular
```

Here, we specified an overall phylogenetic effect using `sp__`, which
also automatically includes a nonphylogenetic i.i.d. effect of species.
`phyr` finds the linked phylogenetic data because we specified the
phylogeny in the `cov_ranef` argument, giving it the name `sp` which
matches `sp__` but without the underscores. We can include any number of
phylogenies or covariance matrices in this way, allowing us to model
multiple sources of covariance in one model. In this example, however,
we will stick to one phylogeny to cover the basics of how to run `pglmm`
models. We use the same phylogeny to model a second phylogenetic random
effect, which is specified as `sp__@site`. This is a “nested”
phylogenetic effect. This means that we are fitting an effect that has a
covariance proportional to the species phylogeny, but independently for
each site (or “nested” in sites). We’ve also included a
disturbance-by-phylogenetic species effect (`(0 + disturbance | sp__)`),
which estimates the degree to which occurrence in disturbed
vs. undisturbed habitat has a phylogenetic signal. Like the main `sp__`
effect, the disturbance-by-`sp__` effect also includes a nonphylogenetic
species-by-disturbance interaction. Let’s look at the results:

``` r

summary(mod)
#> Generalized linear mixed model for binomial data fit by Laplace approximation (maximum likelihood)
#> 
#> Formula: pres ~ disturbance + (1 | sp__) + (1 | site) + (disturbance | sp__) + (1 | sp__@site)
#> 
#> logLik    AIC    BIC 
#> -591.1 1198.2 1242.1 
#> 
#> Random effects:
#>                  Variance Std.Dev
#> 1|sp                3.041  1.7439
#> 1|sp__              0.000  0.0000
#> 1|site              0.000  0.0000
#> disturbance|sp      2.795  1.6718
#> disturbance|sp__    0.000  0.0000
#> 1|sp__@site         0.556  0.7456
#> 
#> Number of observations: 1786; groups: sp, 47; site, 38
#> 
#> Fixed effects:
#>               Value Std.Error Zscore  Pvalue    
#> (Intercept) -3.1765    0.3505 -9.063 < 2e-16 ***
#> disturbance  0.9146    0.3547  2.578 0.00993 ** 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The two largest variances, about equal, are those of the nonphylogenetic
species effect and of the nonphylogenetic disturbance-by-species effect.
This implies that some species are much more common than others, and
that species respond differently to disturbance: there is a clear
community difference between these treatments. The next strongest effect
is the nested phylogenetic effect. But how can we know if this effect is
strong enough to take seriously? One way to get an idea is with
confidence intervals:
[`confint()`](https://rdrr.io/r/stats/confint.html) gives Wald intervals
for the fixed effects and profile likelihood intervals for the variances
of the random terms.

``` r

confint(mod)
#>                       2.5 %     97.5 %
#> (Intercept)      -3.8634182 -2.4895325
#> disturbance       0.2193138  1.6098304
#> 1|sp              1.6256537  5.3140041
#> 1|sp__            0.0000000  2.3504471
#> 1|site            0.0000000  0.1521325
#> disturbance|sp    1.2908422  5.8592992
#> disturbance|sp__  0.0000000  2.1905504
#> 1|sp__@site       0.1743658  1.1961609
```

The interval of the nested phylogenetic effect (`1|sp__@site`) excludes
zero, while those of the phylogenetic species effect (`1|sp__`), the
site effect and the phylogenetic disturbance-by-species effect include
it. Another way is a likelihood ratio test, comparing the model with one
without the nested term with
[`anova()`](https://rdrr.io/r/stats/anova.html):

``` r

mod0 <- update(mod, . ~ . - (1 | sp__@site))
#> boundary (singular) fit: the variances of 1|sp__, disturbance|sp__ are (close to) zero; see ?pglmm_is_singular
anova(mod0, mod)
#> mod0: pres ~ disturbance + (1 | sp__) + (1 | site) + (disturbance | sp__)
#> mod: pres ~ disturbance + (1 | sp__) + (1 | site) + (disturbance | sp__) + (1 | sp__@site)
#> 
#>      npar    AIC    BIC  logLik deviance  Chisq Df Pr(>Chisq)   
#> mod0    7 1206.5 1244.9 -596.24   1192.5                        
#> mod     8 1198.2 1242.1 -591.11   1182.2 10.265  1   0.001356 **
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
function does the same test for one random term at a time, without
having to write the reduced model, and halves the p-value, as a variance
of zero is at the boundary of its range.

``` r

names(mod$ss)
#> [1] "1|sp"             "1|sp__"           "1|site"           "disturbance|sp"  
#> [5] "disturbance|sp__" "1|sp__@site"
test_nested <- phyr::pglmm_profile_LRT(mod, re.number = 6) ## sp__@site is the 6th random effect
test_nested
#> $LR
#> [1] 10.26518
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 0.0006778233
#> 
#> $method
#> [1] "profile"

# alternatively, we can test all random effects
LRTs <- sapply(1:6, FUN = function(x) phyr::pglmm_profile_LRT(mod, re.number = x))
colnames(LRTs) <- names(mod$ss)
t(LRTs)
#>                  LR           df Pr           method   
#> 1|sp             34.34424     1  2.308831e-09 "profile"
#> 1|sp__           2.387424e-11 1  1            "profile"
#> 1|site           1.273293e-11 1  1            "profile"
#> disturbance|sp   12.81122     1  0.0001722734 "profile"
#> disturbance|sp__ 1.591616e-11 1  1            "profile"
#> 1|sp__@site      10.26518     1  0.0006778233 "profile"
```

This result shows that the nested phylogenetic effect is statistically
significant. What does this mean? A model where the within-site
distributions of species are explained by the phylogenetic covariance of
species implies a ‘phylogenetic attraction’ or ‘phylogenetic clustering’
effect, in which closely related species are more likely to be found
together in the same community. The original analysis of these data,
using traditional community phylogenetics methods (null model based),
found that the disturbed sites were phylogenetically clustered but
undisturbed sites were not. If the data are split in this way, and each
split modeled separately, does this result hold up?

``` r

mod_disturbed <- phyr::pglmm(pres ~ (1 | sp__) + (1 | sp__@site) + 
                               (1 | site), 
                             data = oldfield$data %>%
                               dplyr::filter(disturbance == 1), 
                             cov_ranef = list(sp = oldfield$phy),
                             family = "binomial")
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular

mod_undisturbed <- phyr::pglmm(pres ~ (1 | sp__) + (1 | sp__@site) + 
                                 (1 | site), 
                               data = oldfield$data %>%
                                 dplyr::filter(disturbance == 0), 
                               cov_ranef = list(sp = oldfield$phy),
                               family = "binomial")
#> boundary (singular) fit: the variances of 1|sp__, 1|site are (close to) zero; see ?pglmm_is_singular
```

``` r

cat("Disturbed phylogenetic clustering test:\n")
#> Disturbed phylogenetic clustering test:
phyr::pglmm_profile_LRT(mod_disturbed, re.number = 4)
#> $LR
#> [1] 9.599725
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 0.0009730326
#> 
#> $method
#> [1] "profile"
cat("Undisturbed phylogenetic clustering test:\n")
#> Undisturbed phylogenetic clustering test:
phyr::pglmm_profile_LRT(mod_undisturbed, re.number = 4)
#> $LR
#> [1] 0.326269
#> 
#> $df
#> [1] 1
#> 
#> $Pr
#> [1] 0.2839322
#> 
#> $method
#> [1] "profile"
```

The original results hold up to this model-based test of the same
question. We can also get an idea of how well the model fits the data by
plotting the observed and predicted values of the model side-by-side.

``` r

plot_data(mod, predicted = TRUE)
```

![](phyr_example_empirical_files/figure-html/plot_mod-1.png)

The other result from this model is that there is a positive fixed
effect of disturbance (its Wald interval from `confint(mod)` above
excludes zero). In the context of a binomial multivariate model such as
`pglmm`, this means there is an overall increase in the probability of
occurrence in disturbed sites. In other words, disturbed sites have a
higher species richness at the site level (noting that expected alpha
species richness of a site can be expressed as Gamma richness \*
E(prob_site(occurrence))).

Another way to explore the random effects is to use the Bayesian version
of `pglmm` and then look at the shape of the posterior distribution of
our random effect variance terms.

``` r

mod_bayes <- phyr::pglmm(pres ~ disturbance + (1 | sp__) + (1 | site) + 
                     (0 + disturbance | sp__) + (1 | sp__@site), 
                         data = oldfield$data, 
                         cov_ranef = list(sp = oldfield$phy),
                         family = "binomial",
                         bayes = TRUE,
                         prior = "pc.prior.auto")
summary(mod_bayes)
#> Generalized linear mixed model for binomial data fit by Bayesian INLA
#> 
#> Formula: pres ~ disturbance + (1 | sp__) + (1 | site) + (disturbance | sp__) + (1 | sp__@site)
#> 
#> marginal logLik             DIC            WAIC 
#>          -607.9          1121.7          1101.1 
#> 
#> Random effects:
#>                  Variance Std.Dev  lower.CI upper.CI
#> 1|sp              2.68078  1.6373 1.3799517    4.800
#> 1|sp__            0.65899  0.8118 0.0074764    3.816
#> 1|site            0.03267  0.1808 0.0003901    0.169
#> disturbance|sp    2.48153  1.5753 1.0626118    4.905
#> disturbance|sp__  0.64299  0.8019 0.0056897    4.062
#> 1|sp__@site       0.45186  0.6722 0.1474540    1.004
#> 
#> Number of observations: 1786; groups: sp, 47; site, 38
#> 
#> Fixed effects:
#>                Value Std.Error lower.CI upper.CI
#> (Intercept) -3.27792   0.46761 -4.30447 -2.43962
#> disturbance  0.94549   0.43695  0.09537  1.83175
```

“pc.prior.auto” is the default prior of
[`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) (since
phyr 1.9.8), for all families; we give it explicitly here. If you are
interested in the details of this kind of prior (known as a penalized
complexity prior), check out this paper:
<https://arxiv.org/abs/1403.4630>.

The results of this model are consistent with the ML model, which is
good to see. Now we also have lower and upper credible intervals. We can
look at the full approximate marginal posterior distributions of the
random effects and fixed effects with the `plot_bayes` function.

``` r

plot_bayes(mod_bayes, sort = TRUE)
```

![](phyr_example_empirical_files/figure-html/plot_bayes-1.png)

What we are looking for is that the posterior distribution mode is well
away from zero, and that it looks relatively symmetrical. If it were
skewed and crammed up against the left side of the plot, near zero, we
would conclude that the effect is weak (remembering that variance
components cannot be less than or equal to zero, so there will always be
some positive probability mass, and that their credible intervals never
include zero: the lower limits that INLA gives for weak effects are even
somewhat too high). This is a visual check, not a test: for one, use
[`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
or
[`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
with the maximum likelihood fit. The most obvious effects (well away
from zero) are again the species random effect, the
species-by-disturbance random effect, and the nested phylogenetic
effect. In this plot, the 95% credible interval is also plotted, along
with the posterior mean (the point and bar at the bottom of each
density). For the random effects these aren’t too meaningful, but they
can help distinguish genuine effects in the fixed effects. If these
credible intervals overlap zero in the fixed effects, the density will
be plotted with a lighter color to suggest it is not a strong effect.
Here, the credible interval of `disturbance` (0.1 to 1.83) is wider than
its Wald interval from the maximum likelihood fit, and the evidence for
an effect of disturbance is weaker than that for the species effects.

## Model Assumption Checks

The next thing we might want to check is whether assumptions of the
model are met by the data. The typical way to do this is by plotting
and/or analyzing the model residuals. In non-Gaussian models such as
this one, this can be less straightforward. However, `phyr` output
supports the `DHARMa` package, which can generate a generalized type of
residual known as randomized quantile residuals (or sometimes Dunn-Smyth
residuals). These can be calculated and inspected for nearly any error
distribution. We can produce standard diagnostic plots for our `pglmm`
model by simply calling
[`DHARMa::simulateResiduals`](https://florianhartig.github.io/DHARMa/reference/simulateResiduals.html)
on the model object.

``` r

# DHARMa warns that the class of the model is not among those it lists, and the
# simulations from INLA's marginals of the fitted values warn when a draw fails
# (failed draws are redrawn, up to `ntry` times); neither affects the residuals
resids <- suppressWarnings(DHARMa::simulateResiduals(mod_bayes, plot = FALSE, ntry = 50))
plot(resids)
```

![](phyr_example_empirical_files/figure-html/call_dharma-1.png)

The residual plots look pretty good: the points of the QQ plot are close
to the line, and the residuals have the same distribution for low and
high predictions (which take only two values here, those of the two
treatments, without the random effects). The tests of uniformity (KS)
and dispersion can nevertheless be significant, as here: for large
datasets such as this, tests detect small deviations. Thus, it is likely
that the statistical inference we get from the model is pretty good.
Given that we are interested in the effect of disturbance, we may also
want to check that the residuals do not show any strong patterns with
the disturbance treatment. This is simple to do with `DHARMa` as
follows:

``` r

DHARMa::plotResiduals(resids, mod_bayes$data$disturbance)
```

![](phyr_example_empirical_files/figure-html/some_other_plots-1.png)

No problems there. For the model fitted by maximum likelihood (`mod`),
no test is significant:

``` r

resids_mod <- suppressWarnings(DHARMa::simulateResiduals(mod, plot = FALSE))
plot(resids_mod)
```

![](phyr_example_empirical_files/figure-html/call_dharma_mod-1.png)

## Goodness of Fit

Another question about our model is simply how well it fits the data. A
metric appealing in its simplicity is the classic R² metric, which
purports to estimate the proportion of the variance in the response
explained by the model predictors. Once again, though, when using
non-Gaussian errors this can become a bit tricky. An additional
complication is created by models with random effects. Given that random
effects are very flexible model components (for example, nothing stops
you from fitting a random effect for each observation in your dataset),
a straight-up calculation of the variance explained isn’t meaningful.
That said, methods that can produce a useful R² metric in this complex
situation have been developed. The [package
`rr2`](https://github.com/arives/rr2) is able to calculate several
flavors of R², and supports `phyr`’s `pglmm` model object. Let’s try it!

``` r

(r2_mod <- rr2::R2(mod))
#> Models of class pglmm do not have a R2_resid method.
#>    R2_lik   R2_pred 
#> 0.1942609 0.4752688
(r2_bayes <- rr2::R2(mod_bayes))
#> Models of class pglmm do not have a R2_resid method.
#> Models of class pglmm with bayes = TRUE do not have a R2_lik method.
#>   R2_pred 
#> 0.4536907
```

There we go! R²_(pred) = 0.48 for `mod` and 0.45 for `mod_bayes`! We can
think of this as saying roughly 48% (or 45%) of our response’s variance
has been explained by our model, taking into account the various sources
of covariance we modeled, subject to a boatload of assumptions and
caveats of course. That’s handy! See [Ives
(2018)](https://academic.oup.com/sysbio/article/68/2/234/5098616) for
the full description of how this R² works.

## AUC, Specificity, and True Skill Statistics (TSS)

Assessments of predictive accuracy of Species Distribution Models are
generally based on confusion matrices that record the numbers of true
positive, false positive, true negative, and false negative. Such
matrices are straightforward to construct for models providing
presence-absence predictions, which is true for most SDMs. Commonly used
measures for SDMs include Specificity (true negative rate), Sensitivity
(true positive rate), True Skill Statistic (TSS = Sensitivity +
Specificity - 1), and area under the receiver operating characteristic
(ROC) curve (AUC) ([Allouche et
al. 2006](https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/j.1365-2664.2006.01214.x)).
Combining the observed values with the predictions generated by the
[`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md)
function, we can calculate such measures to evaluate the performance of
our models.

``` r

pred_mod = phyr::pglmm_predicted_values(mod)$Y_hat
obs_mod = mod$data$pres
roc_mod <- pROC::roc(obs_mod, pred_mod, percent = T, direction = "<", levels = c(0,1))
(AUC = pROC::auc(roc_mod))
#> Area under the curve: 93.71%
(roc_mod_2 <- pROC::coords(roc_mod, "best", ret = c("sens", "spec"), transpose = F) / 100)
#>   sensitivity specificity
#> 1   0.9052632   0.8201199
(TSS = roc_mod_2[1, "sensitivity"] + roc_mod_2[1, "specificity"] - 1)
#> [1] 0.7253831
plot(ROCR::performance(ROCR::prediction(pred_mod, obs_mod), measure = "tpr", 
                        x.measure = "fpr"), main = "ROC Curve") # ROC curve
```

![](phyr_example_empirical_files/figure-html/perfML-1.png)

We can see that the AUC is pretty high (0.9371039) with the model fitted
with maximum likelihood framework (`mod`). True positive rates and true
negative rates are also both reasonably high. What about the model
fitted with Bayesian framework (`mod_bayes`)? Not surprisingly, the
results are similar to those of `mod`.

``` r

pred_mod_bayes = phyr::pglmm_predicted_values(mod_bayes)$Y_hat
obs_mod_bayes = mod_bayes$data$pres
roc_mod_bayes <- pROC::roc(obs_mod_bayes, pred_mod_bayes, percent = T,
                           direction = "<", levels = c(0,1))
(AUC_bayes = pROC::auc(roc_mod_bayes))
#> Area under the curve: 93.23%
(roc_mod_bayes2 <- pROC::coords(roc_mod_bayes, "best", ret = c("sens", "spec"),
                           transpose = F) / 100)
#>   sensitivity specificity
#> 1   0.8807018   0.8347768
(TSS_bayes = roc_mod_bayes2[1, "sensitivity"] + roc_mod_bayes2[1, "specificity"] - 1)
#> [1] 0.7154786
plot(ROCR::performance(ROCR::prediction(pred_mod_bayes, obs_mod_bayes), measure = "tpr", 
                        x.measure = "fpr"), main = "ROC Curve") # ROC curve
```

![](phyr_example_empirical_files/figure-html/perfBayes-1.png)

Now let’s compare with a model that does not account for phylogenetic
relationships.

``` r

mod_bayes_no_phy <- phyr::pglmm(pres ~ disturbance + (1 | sp) + 
                                  (1 | site) + (0 + disturbance | sp), 
                            data = oldfield$data, 
                            family = "binomial", bayes = T,
                            prior = "pc.prior.auto")

pred_mod_bayes_no_phy = phyr::pglmm_predicted_values(mod_bayes_no_phy)$Y_hat
obs_mod_bayes_no_phy = mod_bayes_no_phy$data$pres
roc_mod_bayes_no_phy <- pROC::roc(obs_mod_bayes_no_phy, pred_mod_bayes_no_phy,
                                  percent = T, direction = "<", levels = c(0,1))
(AUC_bayes_no_phy = pROC::auc(roc_mod_bayes_no_phy))
#> Area under the curve: 90.34%
(roc_mod_bayes_no_phy2 <- pROC::coords(roc_mod_bayes_no_phy, "best", 
                                       ret = c("sens", "spec"), transpose = F) / 100)
#>   sensitivity specificity
#> 1   0.8666667   0.7981346
(TSS_bayes_no_phy = roc_mod_bayes_no_phy2[1, "sensitivity"] + 
    roc_mod_bayes_no_phy2[1, "specificity"] - 1)
#> [1] 0.6648012
plot(ROCR::performance(ROCR::prediction(pred_mod_bayes_no_phy, obs_mod_bayes_no_phy), 
                       measure = "tpr", x.measure = "fpr"), main = "ROC Curve") # ROC curve
```

![](phyr_example_empirical_files/figure-html/perfBayesNoPhy-1.png)

Including species’ phylogenetic relationships in the model improved
these measures. After dropping the phylogenetic random terms from the
model, `AUC` decreased from 0.9323 to 0.9034 and `TSS` decreased from
0.7155 to 0.6648. Note that they are calculated with the data used to
fit the models, and that a model with more random terms follows these
data more closely; data left out of the fit (cross-validation) would be
needed to compare how well the models predict new observations.
