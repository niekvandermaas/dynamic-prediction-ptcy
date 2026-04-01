library(JMbayes2)
library(tidyverse)

#univariable ntprobnp
cox_model_uni <- coxph(Surv(tte, events) ~ 1, dat_com_id)
joint_fit_uni <- jm(cox_model_uni, lmm_fit_nt, time_var = "time", n_iter = 2e+05L, n_burnin = 10000)
summary(joint_fit_uni)
#see HR of joint model uni
round(exp(summary(joint_fit_uni)$Survival[c(1,3,4)]), 2)

#fit a joint model multivariable
joint_fit_1 <- jm(cox_model, lmm_fit_nt, time_var = "time", n_iter = 5000L, n_burnin = 1000L, n_thin = 10)
joint_fit_1 <- update(joint_fit_1, n_iter = 8e+05L, n_burnin = 100000, n_thin = 100)

#only ntprobnp, donor type and prior cvd sign
summary(joint_fit_1)

#only ntprobnp and prior cvd sign
cox_model_2 <- coxph(Surv(tte, events) ~ hfm, dat_com_id)
joint_fit_2 <- jm(cox_model_2, lmm_fit_nt, time_var = "time", n_iter = 8e+05L, n_burnin = 100000, n_thin = 100)
summary(joint_fit_2)

#Joint_fit_2 has the lowest DIC, WAIC, and LPML, so continue with this model
compare_jm(joint_fit_1, joint_fit_2)

# trace plot for the fixed effects in the linear mixed submodels 
traceplot(joint_fit_2, parm = "all")
# density plot for the fixed effects in the linear mixed submodels 
densplot(joint_fit_2, parm = "alphas") 
# cumulative quantile plot for the fixed effects in the linear mixed submodels 
cumuplot(joint_fit_2, parm = "alphas")

#see HR of joint model
round(exp(summary(joint_fit_2)$Survival[c(1,3,4)]), 2)

#calibration interval day 21-180
calibration_plot(joint_fit_2, newdata = dat_long_com, Tstart = 10, Dt = 169.99, df_ns = 2)

calibration_metrics(joint_fit_2, dat_long_com, Tstart = 21, Dt = 158.99)

#AUC
folds <- create_folds(dat_long_com, V = 5, id_var = "patientnr", strata = NULL, seed = 2025)
roc <- tvROC(joint_fit_2, newdata = dat_long_com, Tstart = 21, Dt = 69)
tvAUC(roc)


