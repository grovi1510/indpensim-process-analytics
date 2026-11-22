# 14_pls_calibration.R
# M3.2: PLS calibration of offline penicillin on preprocessed Raman spectra.
# Latent variables chosen by leave-batch-out CV on training batches only.
# Decisions: docs/m3_decisions.md (#4-#7). Test batches are not touched here.
# Data: IndPenSim (simulated), Goldrick et al., Mendeley Data, DOI 10.17632/pdnjz7zz5x.2

library(data.table)
library(pls)        # pls::loadings masks stats::loadings; fit$loadings is used below
library(ggplot2)
source(here::here("R", "theme_portfolio.R"))

d    <- readRDS(here::here("data", "processed", "raman_offline.rds"))
meta <- d$meta
tr   <- which(meta$role == "train")
y    <- meta$P_offline[tr]
b    <- meta$batch[tr]

ranges <- list(main = c(300, 2393), fingerprint = c(300, 1800))  # decision #6
max_lv <- 15                                                     # decision #5

# ---- Leave-batch-out CV ------------------------------------------------------
cv_range <- function(rng) {
  keep <- d$wn_pp >= rng[1] & d$wn_pp <= rng[2]
  df   <- data.frame(y = y)
  df$X <- I(d$X_pp[tr, keep])
  segs <- split(seq_along(tr), b)                      # one batch per fold
  fit  <- plsr(y ~ X, ncomp = max_lv, data = df, validation = "CV",
               segments = segs, method = "kernelpls")
  res  <- fit$validation$pred[, 1, ] - y               # samples x LVs
  tab  <- rbindlist(lapply(seq_len(max_lv), function(a) {
    mse_b <- tapply(res[, a]^2, b, mean)               # per-batch MSE
    data.table(lv     = a,
               mse    = mean(res[, a]^2),
               se_mse = sd(mse_b) / sqrt(length(mse_b)),
               rmsecv = sqrt(mean(res[, a]^2)),
               bias   = mean(res[, a]),
               r2cv   = 1 - sum(res[, a]^2) / sum((y - mean(y))^2))
  }))
  a_min <- tab[which.min(mse), lv]
  a_sel <- tab[mse <= tab[lv == a_min, mse + se_mse], min(lv)]   # one-SE rule
  list(tab = tab, a_min = a_min, a_sel = a_sel, keep = keep,
       n_wn = sum(keep), cv_pred = fit$validation$pred[, 1, a_sel])
}

cv <- lapply(ranges, cv_range)

cv_tab <- rbindlist(lapply(names(cv), function(n) cv[[n]]$tab[, range := n]))
sel <- data.table(range       = names(cv),
                  n_wavenumbers = sapply(cv, `[[`, "n_wn"),
                  lv_min      = sapply(cv, `[[`, "a_min"),
                  lv_selected = sapply(cv, `[[`, "a_sel"))
sel <- cv_tab[sel, on = .(range, lv = lv_selected)][
  , .(range, n_wavenumbers, lv_min, lv_selected = lv,
      rmsecv = round(rmsecv, 3), bias = round(bias, 3), r2cv = round(r2cv, 4))]
print(sel)

fwrite(cv_tab[, .(range, lv, rmsecv = round(rmsecv, 4), se_mse = signif(se_mse, 3),
                  bias = round(bias, 4), r2cv = round(r2cv, 4))],
       here::here("results", "m3_cv_rmsecv.csv"))
fwrite(sel, here::here("results", "m3_lv_selected.csv"))

# RMSECV curves (error bars: between-batch SE, delta method on the MSE scale)
cv_tab[, se_rmse := se_mse / (2 * rmsecv)]
p1 <- ggplot(cv_tab, aes(lv, rmsecv, colour = range)) +
  geom_line() + geom_point(size = 1.5) +
  geom_errorbar(aes(ymin = rmsecv - se_rmse, ymax = rmsecv + se_rmse), width = 0.2) +
  geom_vline(data = sel, aes(xintercept = lv_selected, colour = range), linetype = 2) +
  scale_colour_manual(values = c(main = col_strat[["recipe"]],
                                 fingerprint = col_strat[["operator"]]),
                      labels = c(main = "300-2393 cm-1 (main)",
                                 fingerprint = "300-1800 cm-1 (sensitivity)"),
                      name = NULL) +
  scale_x_continuous(breaks = 1:max_lv) +
  labs(title = "IndPenSim (simulated): leave-batch-out RMSECV by number of latent variables",
       subtitle = "53 training batches; dashed line = selected LVs (one-SE rule)",
       x = "Latent variables", y = "RMSECV (g/L)")
print(p1)
ggsave(here::here("figures", "pls_rmsecv.png"), p1, width = 9, height = 5, dpi = 150)

# ---- Final model: main range, selected LVs, all training batches -------------
m   <- cv$main
A   <- m$a_sel
Xtr <- d$X_pp[tr, m$keep]
fit <- plsr(y ~ X, ncomp = A, data = data.frame(y = y, X = I(Xtr)), method = "kernelpls")

# CV predictions vs reference, and CV residuals vs batch time (time-confound preview)
cvp <- data.table(meta[tr, .(batch, time, strategy)], obs = y, pred = m$cv_pred)
cvp[, res := pred - obs]

p2 <- ggplot(cvp, aes(obs, pred, colour = strategy)) +
  geom_abline(colour = col_ref) +
  geom_point(size = 1, alpha = 0.6) +
  scale_colour_manual(values = col_strat, name = "Strategy") +
  coord_equal() +
  labs(title = sprintf("IndPenSim (simulated): CV predictions, %d LVs", A),
       x = "Offline penicillin (g/L)", y = "Predicted (leave-batch-out, g/L)")
print(p2)
ggsave(here::here("figures", "pls_cv_pred_vs_obs.png"), p2, width = 7, height = 7, dpi = 150)

p3 <- ggplot(cvp, aes(time, res, colour = strategy)) +
  geom_hline(yintercept = 0, colour = col_ref) +
  geom_point(size = 1, alpha = 0.6) +
  scale_colour_manual(values = col_strat, name = "Strategy") +
  labs(title = "IndPenSim (simulated): CV residuals against batch time",
       subtitle = "A trend here would mean the model partly reads batch age",
       x = "Time (h)", y = "Predicted - offline (g/L)")
print(p3)
ggsave(here::here("figures", "pls_cv_residuals_time.png"), p3, width = 9, height = 5, dpi = 150)

# Regression coefficients by wavenumber
coefs <- data.table(wn = d$wn_pp[m$keep], b = as.numeric(coef(fit, ncomp = A)))
p4 <- ggplot(coefs, aes(wn, b)) +
  geom_hline(yintercept = 0, colour = col_ref) +
  geom_line(colour = col_strat[["apc_raman"]], linewidth = 0.3) +
  scale_x_reverse() +
  labs(title = sprintf("IndPenSim (simulated): PLS regression coefficients, %d LVs", A),
       x = expression("Raman shift (cm"^-1*")"), y = "Coefficient")
print(p4)
ggsave(here::here("figures", "pls_coefficients.png"), p4, width = 10, height = 4, dpi = 150)

# ---- Calibration outliers: Hotelling's T² and Q (decision #7: review, don't remove)
Tsc <- unclass(fit$scores)[, 1:A, drop = FALSE]
P   <- unclass(fit$loadings)[, 1:A, drop = FALSE]
T2  <- rowSums(sweep(Tsc^2, 2, apply(Tsc, 2, var), "/"))
E   <- sweep(Xtr, 2, fit$Xmeans) - Tsc %*% t(P)
Q   <- rowSums(E^2)

n      <- nrow(Xtr)
T2_lim <- A * (n - 1) * (n + 1) / (n * (n - A)) * qf(0.99, A, n - A)
g      <- var(Q) / (2 * mean(Q)); h <- 2 * mean(Q)^2 / var(Q)
Q_lim  <- g * qchisq(0.99, h)                          # Box approximation

out <- data.table(meta[tr, .(batch, time, strategy)], T2, Q)
out[, `:=`(T2_out = T2 > T2_lim, Q_out = Q > Q_lim)]
cat(sprintf("Samples beyond 99%% limits: T2 %d, Q %d of %d (about %d expected by chance each)\n",
            sum(out$T2_out), sum(out$Q_out), n, round(0.01 * n)))

by_batch <- out[, .(n = .N, n_T2 = sum(T2_out), n_Q = sum(Q_out),
                    max_T2_ratio = round(max(T2) / T2_lim, 2),
                    max_Q_ratio  = round(max(Q) / Q_lim, 2)),
                by = .(batch, strategy)][order(-(n_T2 + n_Q), -max_Q_ratio)]
print(by_batch[n_T2 + n_Q > 0])
fwrite(by_batch, here::here("results", "m3_calibration_outliers.csv"))

flag <- by_batch[n_T2 + n_Q >= 2, batch]
p5 <- ggplot(out, aes(T2, Q, colour = strategy)) +
  geom_point(size = 1, alpha = 0.6) +
  geom_vline(xintercept = T2_lim, linetype = 2, colour = col_ref) +
  geom_hline(yintercept = Q_lim,  linetype = 2, colour = col_ref) +
  geom_text(data = out[batch %in% flag & (T2_out | Q_out)],
            aes(label = batch), size = 2.5, vjust = -0.6, show.legend = FALSE) +
  scale_colour_manual(values = col_strat, name = "Strategy") +
  labs(title = "IndPenSim (simulated): calibration samples, Hotelling's T² vs Q",
       subtitle = "Dashed = 99% limits; labels = batches with 2+ samples beyond a limit",
       x = "Hotelling's T²", y = "Q (residual sum of squares)")
print(p5)
ggsave(here::here("figures", "pls_calibration_T2_Q.png"), p5, width = 8, height = 6, dpi = 150)

# ---- Save the model (data/ is git-ignored; this script rebuilds it) -----------
saveRDS(list(fit = fit, ncomp = A, keep = m$keep, wn = d$wn_pp[m$keep],
             range = ranges$main, pp = d$pp, T2_lim = T2_lim, Q_lim = Q_lim,
             score_var = apply(Tsc, 2, var)),
        here::here("data", "processed", "pls_model.rds"))
