# Package index

## Phylogenetic Diversity

Functions to calculate alpha and beta phylogenetic diversity

- [`phylo_alpha()`](https://daijiang.github.io/phyr/reference/phylo_alpha.md)
  : Phylogenetic alpha diversity: PD, PE, MPD, MNTD, VPD, PSV, PSR, PSE
  and PSC
- [`psv()`](https://daijiang.github.io/phyr/reference/psd.md)
  [`psr()`](https://daijiang.github.io/phyr/reference/psd.md)
  [`pse()`](https://daijiang.github.io/phyr/reference/psd.md)
  [`psc()`](https://daijiang.github.io/phyr/reference/psd.md)
  [`psv.spp()`](https://daijiang.github.io/phyr/reference/psd.md)
  [`psd()`](https://daijiang.github.io/phyr/reference/psd.md) :
  Phylogenetic Species Diversity Metrics
- [`mpd()`](https://daijiang.github.io/phyr/reference/mpd.md) : Mean
  pairwise phylogenetic distance (MPD) and its exact standardized effect
  size (NRI)
- [`pd()`](https://daijiang.github.io/phyr/reference/pd.md) : Faith's
  phylogenetic diversity (PD) and its exact standardized effect size
- [`phylo_beta()`](https://daijiang.github.io/phyr/reference/phylo_beta.md)
  : Phylogenetic beta diversity: PhyloSor, UniFrac, weighted UniFrac and
  PCD
- [`pcd()`](https://daijiang.github.io/phyr/reference/pcd.md) : pairwise
  site phylogenetic community dissimilarity (PCD) within a community
- [`pcd_pred()`](https://daijiang.github.io/phyr/reference/pcd_pred.md)
  : Predicted PCD with species pool

## Phylogenetic Correlations

Functions to calculate correlations while accounting for phylogenetic
relationships.

- [`cor_phylo()`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  [`boot_ci(`*`<cor_phylo>`*`)`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  [`print(`*`<cor_phylo>`*`)`](https://daijiang.github.io/phyr/reference/cor_phylo.md)
  : Correlations among multiple variates with phylogenetic signal

- [`tidy(`*`<cor_phylo>`*`)`](https://daijiang.github.io/phyr/reference/tidy.cor_phylo.md)
  [`glance(`*`<cor_phylo>`*`)`](https://daijiang.github.io/phyr/reference/tidy.cor_phylo.md)
  : Tidy and glance methods for cor_phylo

- [`boot_ci()`](https://daijiang.github.io/phyr/reference/boot_ci.md) :
  Generic method to output bootstrap confidence intervals from an object

- [`refit_boots()`](https://daijiang.github.io/phyr/reference/refit_boots.md)
  [`print(`*`<cp_refits>`*`)`](https://daijiang.github.io/phyr/reference/refit_boots.md)
  :

  Refit bootstrap replicates that failed to converge in a call to
  `cor_phylo`

## PGLMM: fitting models

Phylogenetic generalized linear mixed models for communities and
comparative data: families, random terms, maximum likelihood or INLA.

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) :
  Phylogenetic Generalized Linear Mixed Model for Community Data
- [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`predict(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`residuals(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`fitted(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`simulate(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`model.frame(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`model.matrix(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`weights(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  : Phylogenetic Generalized Linear Mixed Model for Comparative Data
- [`pglmm_control()`](https://daijiang.github.io/phyr/reference/pglmm_control.md)
  : Settings of the optimizer and of INLA for pglmm()
- [`pglmm-families`](https://daijiang.github.io/phyr/reference/pglmm-families.md)
  : Families of pglmm()
- [`pglmm-engines`](https://daijiang.github.io/phyr/reference/pglmm-engines.md)
  : How pglmm() fits models by maximum likelihood
- [`pglmm-bayes`](https://daijiang.github.io/phyr/reference/pglmm-bayes.md)
  : Bayesian fits of pglmm() with INLA
- [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  : Mesh for a spatial random term of pglmm()
- [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  : Autocorrelation in time (AR1) for a random term of pglmm()
- [`update(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/update.communityPGLMM.md)
  : Update and refit a pglmm model

## PGLMM: estimates and tests

Coefficients, variances, confidence intervals and model comparison.

- [`summary(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/summary.communityPGLMM.md)
  [`print(`*`<summary.communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/summary.communityPGLMM.md)
  : Summary information of fitted model
- [`summary(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/summary.pglmm_compare.md)
  [`print(`*`<summary.pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/summary.pglmm_compare.md)
  : Summary information of fitted pglmm_compare model
- [`print(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/print.communityPGLMM.md)
  : Print summary information of fitted model
- [`print(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/print.pglmm_compare.md)
  : Print summary information of fitted model
- [`fixef(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/fixef.md)
  : Extract fixed-effects estimates
- [`ranef(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/ranef.md)
  [`print(`*`<ranef.pglmm>`*`)`](https://daijiang.github.io/phyr/reference/ranef.md)
  [`as.data.frame(`*`<ranef.pglmm>`*`)`](https://daijiang.github.io/phyr/reference/ranef.md)
  : Extract group-level estimates of random effects
- [`coef(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/coef.communityPGLMM.md)
  [`df.residual(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/coef.communityPGLMM.md)
  : Fixed effects of a fitted pglmm
- [`VarCorr(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/VarCorr.md)
  : Extract variances of random terms
- [`vcov(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/vcov.communityPGLMM.md)
  : Covariance matrix of the fixed effects
- [`sigma(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/sigma.communityPGLMM.md)
  [`deviance(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/sigma.communityPGLMM.md)
  : Residual standard deviation and deviance of a communityPGLMM model
- [`confint(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/confint.communityPGLMM.md)
  : Confidence intervals for the parameters of a fitted pglmm
- [`anova(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/anova.communityPGLMM.md)
  : Likelihood ratio tests of nested models
- [`logLik(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/logLik.communityPGLMM.md)
  : Log-likelihood of a communityPGLMM Model
- [`AIC(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/AIC.communityPGLMM.md)
  [`BIC(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/AIC.communityPGLMM.md)
  : AIC and BIC of communityPGLMM models
- [`extractAIC(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/extractAIC.communityPGLMM.md)
  : AIC of a communityPGLMM model for drop1() and step()
- [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  : Testing statistical significance of random effect
- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  : Parametric bootstrap likelihood ratio test of nested models
- [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)
  [`print(`*`<pglmm_heterogeneity>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)
  : Heterogeneity of models with known sampling variances
- [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md)
  : Is a fitted PGLMM at the boundary (singular)?
- [`pglmm_diagnose()`](https://daijiang.github.io/phyr/reference/pglmm_diagnose.md)
  [`print(`*`<pglmm_diagnose>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_diagnose.md)
  : Check a fitted PGLMM for problems
- [`pglmm_posterior_draws()`](https://daijiang.github.io/phyr/reference/pglmm_posterior_draws.md)
  : Posterior draws of the parameters of a Bayesian model
- [`plot_bayes()`](https://daijiang.github.io/phyr/reference/plot_bayes.md)
  : plot_bayes generic

## PGLMM: predictions and diagnostics

Predictions, residuals, simulations and plots.

- [`predict(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md)
  : Predict Function for communityPGLMM Model Objects
- [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md)
  : Predicted values of PGLMM
- [`fitted(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/fitted.communityPGLMM.md)
  : Fitted values for communityPGLMM
- [`residuals(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/residuals.communityPGLMM.md)
  : Residuals of communityPGLMM objects
- [`simulate(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/simulate.communityPGLMM.md)
  : Simulate from a communityPGLMM object
- [`plot_data()`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md)
  [`plot_bayes(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md)
  : Plot the original dataset and predicted values (optional)
- [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  [`pglmm_plot_re()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  : Visualize random terms of communityPGLMMs

## PGLMM: other packages and data of the model

Tables, marginal effects and the parts of a model.

- [`pglmm-packages`](https://daijiang.github.io/phyr/reference/pglmm-packages.md)
  [`pglmm-marginal-effects`](https://daijiang.github.io/phyr/reference/pglmm-packages.md)
  [`pglmm-emmeans`](https://daijiang.github.io/phyr/reference/pglmm-packages.md)
  [`pglmm-marginaleffects`](https://daijiang.github.io/phyr/reference/pglmm-packages.md)
  [`pglmm-ggeffects`](https://daijiang.github.io/phyr/reference/pglmm-packages.md)
  : Marginal effects, effect plots and tables of pglmm() models with
  other packages

- [`tidy(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/tidy.communityPGLMM.md)
  [`glance(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/tidy.communityPGLMM.md)
  : Tidy and glance methods for pglmm fits

- [`augment(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/augment.communityPGLMM.md)
  : Data with the fitted values and residuals of a pglmm

- [`terms(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/pglmm-terms.md)
  [`model.matrix(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/pglmm-terms.md)
  : Terms and model matrix of the fixed effects of a PGLMM

- [`pglmm-bayes`](https://daijiang.github.io/phyr/reference/pglmm-bayes.md)
  : Bayesian fits of pglmm() with INLA

- [`pglmm-engines`](https://daijiang.github.io/phyr/reference/pglmm-engines.md)
  : How pglmm() fits models by maximum likelihood

- [`pglmm-families`](https://daijiang.github.io/phyr/reference/pglmm-families.md)
  : Families of pglmm()

- [`pglmm_matrix_structure()`](https://daijiang.github.io/phyr/reference/pglmm-matrix-structure.md)
  : Covariance matrix of the observations given by random terms

- [`pglmm_plot_ranef()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  [`pglmm_plot_re()`](https://daijiang.github.io/phyr/reference/pglmm-plot-re.md)
  : Visualize random terms of communityPGLMMs

- [`pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.md)
  : Predicted values of PGLMM

- [`pglmm_profile_LRT()`](https://daijiang.github.io/phyr/reference/pglmm-profile-LRT.md)
  : Testing statistical significance of random effect

- [`pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.md) :
  Phylogenetic Generalized Linear Mixed Model for Community Data

- [`pglmm_ar1()`](https://daijiang.github.io/phyr/reference/pglmm_ar1.md)
  : Autocorrelation in time (AR1) for a random term of pglmm()

- [`pglmm_boot_LRT()`](https://daijiang.github.io/phyr/reference/pglmm_boot_LRT.md)
  : Parametric bootstrap likelihood ratio test of nested models

- [`pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`predict(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`residuals(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`fitted(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`simulate(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`model.frame(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`model.matrix(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  [`weights(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_compare.md)
  : Phylogenetic Generalized Linear Mixed Model for Comparative Data

- [`pglmm_control()`](https://daijiang.github.io/phyr/reference/pglmm_control.md)
  : Settings of the optimizer and of INLA for pglmm()

- [`pglmm_diagnose()`](https://daijiang.github.io/phyr/reference/pglmm_diagnose.md)
  [`print(`*`<pglmm_diagnose>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_diagnose.md)
  : Check a fitted PGLMM for problems

- [`pglmm_heterogeneity()`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)
  [`print(`*`<pglmm_heterogeneity>`*`)`](https://daijiang.github.io/phyr/reference/pglmm_heterogeneity.md)
  : Heterogeneity of models with known sampling variances

- [`pglmm_iV()`](https://daijiang.github.io/phyr/reference/pglmm_iV.md)
  : Inverse of the covariance matrix of a fitted PGLMM

- [`pglmm_is_singular()`](https://daijiang.github.io/phyr/reference/pglmm_is_singular.md)
  : Is a fitted PGLMM at the boundary (singular)?

- [`pglmm_mesh()`](https://daijiang.github.io/phyr/reference/pglmm_mesh.md)
  : Mesh for a spatial random term of pglmm()

- [`pglmm_posterior_draws()`](https://daijiang.github.io/phyr/reference/pglmm_posterior_draws.md)
  : Posterior draws of the parameters of a Bayesian model

- [`prep_dat_pglmm()`](https://daijiang.github.io/phyr/reference/prep_dat_pglmm.md)
  :

  Prepare data for `pglmm`

- [`print(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/print.pglmm_compare.md)
  : Print summary information of fitted model

- [`ranef(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/ranef.md)
  [`print(`*`<ranef.pglmm>`*`)`](https://daijiang.github.io/phyr/reference/ranef.md)
  [`as.data.frame(`*`<ranef.pglmm>`*`)`](https://daijiang.github.io/phyr/reference/ranef.md)
  : Extract group-level estimates of random effects

- [`summary(`*`<pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/summary.pglmm_compare.md)
  [`print(`*`<summary.pglmm_compare>`*`)`](https://daijiang.github.io/phyr/reference/summary.pglmm_compare.md)
  : Summary information of fitted pglmm_compare model

- [`AIC(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/AIC.communityPGLMM.md)
  [`BIC(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/AIC.communityPGLMM.md)
  : AIC and BIC of communityPGLMM models

- [`VarCorr(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/VarCorr.md)
  : Extract variances of random terms

- [`anova(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/anova.communityPGLMM.md)
  : Likelihood ratio tests of nested models

- [`coef(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/coef.communityPGLMM.md)
  [`df.residual(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/coef.communityPGLMM.md)
  : Fixed effects of a fitted pglmm

- [`confint(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/confint.communityPGLMM.md)
  : Confidence intervals for the parameters of a fitted pglmm

- [`extractAIC(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/extractAIC.communityPGLMM.md)
  : AIC of a communityPGLMM model for drop1() and step()

- [`family(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/family.communityPGLMM.md)
  : Family of a fitted pglmm

- [`fitted(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/fitted.communityPGLMM.md)
  : Fitted values for communityPGLMM

- [`fixef(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/fixef.md)
  : Extract fixed-effects estimates

- [`formula(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/formula.communityPGLMM.md)
  : Formula of a fitted pglmm

- [`logLik(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/logLik.communityPGLMM.md)
  : Log-likelihood of a communityPGLMM Model

- [`model.frame(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/model.frame.communityPGLMM.md)
  : Extracting the Model Frame from a communityPGLMM Model object

- [`nobs(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/nobs.communityPGLMM.md)
  : Number of observations of a fitted pglmm

- [`plot_data()`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md)
  [`plot_bayes(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/pglmm-plot-data.md)
  : Plot the original dataset and predicted values (optional)

- [`predict(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/predict.communityPGLMM.md)
  : Predict Function for communityPGLMM Model Objects

- [`print(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/print.communityPGLMM.md)
  : Print summary information of fitted model

- [`residuals(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/residuals.communityPGLMM.md)
  : Residuals of communityPGLMM objects

- [`sigma(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/sigma.communityPGLMM.md)
  [`deviance(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/sigma.communityPGLMM.md)
  : Residual standard deviation and deviance of a communityPGLMM model

- [`simulate(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/simulate.communityPGLMM.md)
  : Simulate from a communityPGLMM object

- [`summary(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/summary.communityPGLMM.md)
  [`print(`*`<summary.communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/summary.communityPGLMM.md)
  : Summary information of fitted model

- [`update(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/update.communityPGLMM.md)
  : Update and refit a pglmm model

- [`vcov(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/vcov.communityPGLMM.md)
  : Covariance matrix of the fixed effects

- [`weights(`*`<communityPGLMM>`*`)`](https://daijiang.github.io/phyr/reference/weights.communityPGLMM.md)
  : Prior weights of a communityPGLMM model

- [`get_design_matrix()`](https://daijiang.github.io/phyr/reference/get_design_matrix_pglmm.md)
  : Design matrices of a model

## Phylogenetic Signal

Pagel’s lambda and Blomberg’s K, with known measurement error, in linear
time.

- [`phylo_signal()`](https://daijiang.github.io/phyr/reference/phylo_signal.md)
  : Phylogenetic signal with known measurement error
- [`tidy(`*`<phylo_signal>`*`)`](https://daijiang.github.io/phyr/reference/tidy.phylo_signal.md)
  [`glance(`*`<phylo_signal>`*`)`](https://daijiang.github.io/phyr/reference/tidy.phylo_signal.md)
  [`nobs(`*`<phylo_signal>`*`)`](https://daijiang.github.io/phyr/reference/tidy.phylo_signal.md)
  : Tidy and glance methods for phylogenetic signal

## Helper Functions

Functions to help with data processing.

- [`vcv2()`](https://daijiang.github.io/phyr/reference/vcv2.md) : Create
  phylogenetic var-cov matrix
- [`rm_site_noobs()`](https://daijiang.github.io/phyr/reference/rm_site_noobs.md)
  : Remove sites that have no observations of any species
- [`rm_sp_noobs()`](https://daijiang.github.io/phyr/reference/rm_sp_noobs.md)
  : Remove species that are not observed in any site
- [`` `%nin%` ``](https://daijiang.github.io/phyr/reference/nin.md) :
  Not in
- [`align_comm_V()`](https://daijiang.github.io/phyr/reference/align_comm_V.md)
  : Create phylogenetic var-cov matrix based on phylogeny and community
  data
- [`match_comm_tree()`](https://daijiang.github.io/phyr/reference/match_comm_tree.md)
  : Match phylogeny with community data

## Data Sets

Example data sets used in the package

- [`comm_a`](https://daijiang.github.io/phyr/reference/comm_a.md) :
  Example community data
- [`comm_b`](https://daijiang.github.io/phyr/reference/comm_b.md) :
  Example community data
- [`traits`](https://daijiang.github.io/phyr/reference/traits.md) :
  Example species traits data
- [`phylotree`](https://daijiang.github.io/phyr/reference/phylotree.md)
  : Example phylogeny
- [`envi`](https://daijiang.github.io/phyr/reference/envi.md) : Example
  environmental data
- [`oldfield`](https://daijiang.github.io/phyr/reference/oldfield.md) :
  Phylogeny and community data from an Oldfield ecosystem in Southern
  Ontario, Canada
