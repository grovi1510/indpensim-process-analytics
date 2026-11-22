# 14a_preprocessing_cv.R
# M3.2 check: the pre-registered preprocessing (SNV + SG 1st derivative) gave
# RMSECV 4.5 g/L with the LV count hitting the search cap. Compare preprocessing
# options and a time-only benchmark, all by leave-batch-out CV on TRAINING
# batches only. The test set stays closed.
# Data: IndPenSim (simulated), Goldrick et al., Mendeley Data, DOI 10.17632/pdnjz7zz5x.2

library(data.table)
library(pls)
library(prospectr)
library(splines)
library(ggplot2)
source(here::here("R", "theme_portfolio.R"))

d    <- readRDS(here::here("data", "processed", "raman_offline.rds"))
meta <- d$meta
tr   <- which(meta$role == "train")
y    <- meta$P_offline[tr]
b    <- meta$batch[tr]
t_h  <- meta$time[tr]
segs <- split(seq_along(tr), b)                         # one batch per fold
rng  <- c(300, 2393)                                    # decision #6
max_lv <- 25                                            # wider than 15 to see the curve turn

cv_pls <- function(X) {
  df   <- data.frame(y = y); df$X <- I(X)
  fit  <- plsr(y ~ X, ncomp = max_lv, data = df, validation = "CV",
               segments = segs, method = "kernelpls")
  res  <- fit$validation$pred[, 1, ] - y
  rbindlist(lapply(seq_len(max_lv), function(a) {
    mse_b <- tapply(res[, a]^2, b, mean)
    data.table(lv = a, mse = mean(res[, a]^2),
               se_mse = sd(mse_b) / sqrt(length(mse_b)),
               rmsecv = sqrt(mean(res[, a]^2)),
               r2cv   = 1 - sum(res[, a]^2) / sum((y - mean(y))^2))
  }))
}

trim <- function(X, wn) X[, wn >= rng[1] & wn <= rng[2]]
Xr   <- d$X_raw[tr, ]
wn   <- d$wn_raw
sg   <- function(X) savitzkyGolay(X, m = 1, p = 2, w = 15)
wn_sg <- as.numeric(colnames(sg(Xr[1:2, ])))

opts <- list(
  raw     = trim(Xr, wn),
  snv     = trim(standardNormalVariate(Xr), wn),
  sg1     = trim(sg(Xr), wn_sg),
  snv_sg1 = trim(sg(standardNormalVariate(Xr)), wn_sg)  # pre-registered (#4)
)

tabs <- rbindlist(lapply(names(opts), function(o) cv_pls(opts[[o]])[, prep := o]))

summ <- tabs[, {
  a_min <- lv[which.min(mse)]
  a_sel <- min(lv[mse <= mse[lv == a_min] + se_mse[lv == a_min]])   # one-SE rule
  .(lv_min = a_min, lv_selected = a_sel,
    rmsecv = round(rmsecv[lv == a_sel], 3), r2cv = round(r2cv[lv == a_sel], 4))
}, by = prep]

# Time-only benchmark: penicillin predicted from batch time alone (natural spline),
# same leave-batch-out folds. A useful Raman model must beat this clearly.
pred_t <- numeric(length(y))
for (s in segs) {
  fit_t <- lm(y ~ ns(t_h, df = 6), data = data.frame(y = y[-s], t_h = t_h[-s]))
  pred_t[s] <- predict(fit_t, newdata = data.frame(t_h = t_h[s]))
}
summ <- rbind(summ, data.table(prep = "time_only_benchmark", lv_min = NA, lv_selected = NA,
                               rmsecv = round(sqrt(mean((pred_t - y)^2)), 3),
                               r2cv = round(1 - sum((pred_t - y)^2) / sum((y - mean(y))^2), 4)))
print(summ)
fwrite(summ, here::here("results", "m3_preprocessing_cv.csv"))

p <- ggplot(tabs, aes(lv, rmsecv, colour = prep)) +
  geom_line() + geom_point(size = 1) +
  geom_hline(yintercept = summ[prep == "time_only_benchmark", rmsecv], linetype = 2, colour = col_ref) +
  scale_colour_manual(values = c(raw = col_strat[["recipe"]], snv = col_strat[["operator"]],
                                 sg1 = col_strat[["apc_raman"]], snv_sg1 = col_ref),
                      name = "Preprocessing") +
  labs(title = "IndPenSim (simulated): leave-batch-out RMSECV by preprocessing",
       subtitle = "Training batches only, 300-2393 cm-1; dashed = time-only benchmark",
       x = "Latent variables", y = "RMSECV (g/L)")
print(p)
ggsave(here::here("figures", "pls_preprocessing_cv.png"), p, width = 9, height = 5, dpi = 150)
