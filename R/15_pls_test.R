# 15_pls_test.R
# M3.3: one-time test of the 2-LV PLS model on batches it never saw.
# Acceptance criteria fixed before this was run: docs/m3_decisions.md #9.
# Re-runs are deterministic (no refitting); output tables were added after the
# first run (time bins, fault T2 table, limits) without changing any result.
# Data: IndPenSim (simulated), Goldrick et al., Mendeley Data, DOI 10.17632/pdnjz7zz5x.2

library(data.table)
library(pls)
library(prospectr)
library(splines)
library(ggplot2)
source(here::here("R", "theme_portfolio.R"))

d   <- readRDS(here::here("data", "processed", "raman_offline.rds"))
mod <- readRDS(here::here("data", "processed", "pls_model.rds"))
stopifnot(!d$pp$snv, identical(d$wn_pp[mod$keep], mod$wn))   # same preprocessing and range as calibration
A    <- mod$ncomp
meta <- copy(d$meta)

crit <- list(rmsep = 0.5, bias = 0.1, slope = c(0.97, 1.03))  # decision #9, set Nov 27 before testing

pls_predict <- function(X) as.numeric(predict(mod$fit, newdata = data.frame(X = I(X)), ncomp = A))

proj <- unclass(mod$fit$projection)[, 1:A, drop = FALSE]
Pld  <- unclass(mod$fit$loadings)[, 1:A, drop = FALSE]
t2q  <- function(X) {
  Xc <- sweep(X, 2, mod$fit$Xmeans)
  Tn <- Xc %*% proj
  list(T2 = rowSums(sweep(Tn^2, 2, mod$score_var, "/")),
       Q  = rowSums((Xc - Tn %*% t(Pld))^2))
}

metrics <- function(obs, pred) {
  r  <- pred - obs
  sl <- coef(lm(pred ~ obs))
  list(n = length(r), rmsep = sqrt(mean(r^2)), bias = mean(r), sep = sd(r),
       slope = unname(sl[2]), intercept = unname(sl[1]), r2 = cor(obs, pred)^2)
}

# ---- Predict every offline sample (train rows only feed the limits and benchmark)
X <- d$X_pp[, mod$keep]
meta[, pred := pls_predict(X)]
meta[, res  := pred - P_offline]
tq <- t2q(X)
meta[, `:=`(T2 = tq$T2, Q = tq$Q)]

# ---- Acceptance: the 27 test batches ------------------------------------------
test <- meta[role == "test"]
acc  <- rbind(test[, metrics(P_offline, pred)][, set := "all test"],
              test[, metrics(P_offline, pred), by = .(set = strategy)], use.names = TRUE)
setcolorder(acc, "set")
acc[, `:=`(pass_rmsep = rmsep <= crit$rmsep,
           pass_bias  = abs(bias) <= crit$bias,
           pass_slope = slope >= crit$slope[1] & slope <= crit$slope[2])]
acc[set != "all test", pass_slope := NA]                       # slope applies to the full set
acc[, verdict := fifelse(pass_rmsep & pass_bias & (is.na(pass_slope) | pass_slope), "PASS", "FAIL")]
num <- c("rmsep", "bias", "sep", "slope", "intercept", "r2")
acc[, (num) := lapply(.SD, round, 4), .SDcols = num]
cat("\n== Acceptance (decision #9) ==\n"); print(acc)
fwrite(acc, here::here("results", "m3_test_acceptance.csv"))

# ---- Reported, not pass/fail -------------------------------------------------
# By group
info <- meta[role != "train", metrics(P_offline, pred), by = role]
info[, (num) := lapply(.SD, round, 4), .SDcols = num]
cat("\n== All held-out groups ==\n"); print(info)

# By batch
by_batch <- meta[role != "train",
                 .(n = .N, rmsep = round(sqrt(mean(res^2)), 3), bias = round(mean(res), 3),
                   max_abs = round(max(abs(res)), 2), final_P = round(P_offline[which.max(time)], 1)),
                 by = .(batch, role, strategy)][order(role, -rmsep)]
fwrite(by_batch, here::here("results", "m3_test_by_batch.csv"))
cat("\n== Worst 5 batches per group ==\n"); print(by_batch[, head(.SD, 5), by = role])

# Batch-age check (#8): time-only benchmark fitted on training batches
fit_t <- lm(P_offline ~ ns(time, df = 6), data = meta[role == "train"])
meta[, pred_time := predict(fit_t, newdata = meta)]
bench <- meta[role != "train", .(rmsep_pls       = round(sqrt(mean(res^2)), 3),
                                 rmsep_time_only = round(sqrt(mean((pred_time - P_offline)^2)), 3)),
              by = role]
cat("\n== PLS vs time-only benchmark ==\n"); print(bench)

meta[, t_bin := cut(time, seq(0, 312, 24), include.lowest = TRUE)]
time_tab <- meta[role == "test", .(n = .N, mean_res = round(mean(res), 3),
                                   rmse = round(sqrt(mean(res^2)), 3)), keyby = t_bin]
cat("\n== Test errors by batch time ==\n"); print(time_tab)
fwrite(time_tab, here::here("results", "m3_test_time_bins.csv"))

# T² / Q: empirical 99th percentiles of the training samples (#9)
lim <- meta[role == "train", .(T2 = quantile(T2, 0.99), Q = quantile(Q, 0.99))]
meta[, beyond := T2 > lim$T2 | Q > lim$Q]
tq_tab <- meta[, .(n = .N, pct_beyond_T2 = round(100 * mean(T2 > lim$T2), 1),
                   pct_beyond_Q = round(100 * mean(Q > lim$Q), 1)), by = role]
cat("\n== Share of samples beyond training 99th percentiles ==\n"); print(tq_tab)

# Which fault batches leave the calibration space, and when (compare with fault onset)
fault_t2 <- meta[role == "test_fault" & T2 > lim$T2,
                 .(n_T2 = .N, first_h = min(time), last_h = max(time),
                   final_P = round(meta[batch == .BY$batch][which.max(time), P_offline], 1)),
                 by = batch]
fault_t2 <- fread(here::here("results", "fault_detection.csv"))[, .(batch, onset_h)][fault_t2, on = "batch"]
cat("\n== Fault batches beyond the T2 limit ==\n"); print(fault_t2)
fwrite(fault_t2, here::here("results", "m3_fault_T2.csv"))
fwrite(lim, here::here("results", "m3_T2_Q_limits.csv"))

held <- info[, .(role, n, rmsep, bias, slope, r2)][bench, on = "role"][
  tq_tab[role != "train", !"n"], on = "role"]
fwrite(held, here::here("results", "m3_test_groups.csv"))

# ---- 90 h event window: dense predictions vs simulated penicillin ------------
# Offline samples are 12 h apart and miss the event, so predict every 0.2 h from
# 76 to 104 h for the event batches. Reference here is the simulator's own P
# (not available in a real plant); expect a bias near -0.09 g/L because the model
# was calibrated on offline values, which read about 0.09 g/L low (#1).
ev  <- fread(here::here("splits", "batch_split.csv"))[disturbance_90h == TRUE, batch]
f   <- here::here("data", "raw", "100_Batches_IndPenSim_V3.csv")
hdr <- suppressWarnings(names(fread(f, nrows = 0)))
raman_cols <- hdr[40:2239]
all_names  <- c(hdr[1:33], "PAT_ref", hdr[37:39], raman_cols)
cmd <- sprintf("awk -F, 'NR > 1 && $1 >= 76 && $1 <= 104 && index(\",%s,\", \",\" $36 \",\") > 0' '%s'",
               paste(ev, collapse = ","), f)
dense <- fread(cmd = cmd, header = FALSE)
setnames(dense, all_names)

Xd <- savitzkyGolay(as.matrix(dense[, ..raman_cols]),
                    m = mod$pp$sg_deriv, p = mod$pp$sg_poly, w = mod$pp$sg_window)
stopifnot(identical(as.numeric(colnames(Xd))[mod$keep], mod$wn))
Xd  <- Xd[, mod$keep]
tqd <- t2q(Xd)
ew  <- data.table(batch = dense$`Batch ID`, time = dense$`Time (h)`,
                  P_sim = dense$`Penicillin concentration(P:g/L)`,
                  pred = pls_predict(Xd), T2 = tqd$T2, Q = tqd$Q)
ew[, phase := factor(fcase(time < 86, "before (76-86 h)",
                           time < 92, "event (86-92 h)",
                           default   = "after (92-104 h)"),
                     levels = c("before (76-86 h)", "event (86-92 h)", "after (92-104 h)"))]
ev_tab <- ew[, .(n = .N, rmse_vs_sim = round(sqrt(mean((pred - P_sim)^2)), 3),
                 bias_vs_sim = round(mean(pred - P_sim), 3),
                 pct_beyond_T2 = round(100 * mean(T2 > lim$T2), 1),
                 pct_beyond_Q  = round(100 * mean(Q > lim$Q), 1)), keyby = phase]
cat("\n== Event batches, 76-104 h, every 0.2 h ==\n"); print(ev_tab)
fwrite(ev_tab, here::here("results", "m3_event_window.csv"))

# ---- Figures -----------------------------------------------------------------
role_lab <- c(test = "Test (27 batches)", test_disturbance = "90 h event (10)",
              test_fault = "Faults 91-100 (10)")
ho <- meta[role != "train"][, role_f := factor(role_lab[role], levels = role_lab)]

p1 <- ggplot(ho, aes(P_offline, pred, colour = strategy)) +
  geom_abline(colour = col_ref) +
  geom_point(size = 1, alpha = 0.7) +
  facet_wrap(~ role_f) +
  scale_colour_manual(values = col_strat, name = "Strategy") +
  coord_equal() +
  labs(title = sprintf("IndPenSim (simulated): PLS predictions on held-out batches (%d LVs)", A),
       x = "Offline penicillin (g/L)", y = "Predicted (g/L)")
print(p1)
ggsave(here::here("figures", "pls_test_pred_vs_obs.png"), p1, width = 12, height = 5, dpi = 150)

p2 <- ggplot(ho, aes(time, res, colour = strategy)) +
  geom_hline(yintercept = 0, colour = col_ref) +
  geom_hline(yintercept = c(-1, 1) * crit$rmsep, linetype = 3, colour = col_ref) +
  geom_point(size = 1, alpha = 0.7) +
  facet_wrap(~ role_f, ncol = 1) +
  scale_colour_manual(values = col_strat, name = "Strategy") +
  labs(title = "IndPenSim (simulated): prediction errors against batch time, held-out batches",
       subtitle = "Dotted = ± RMSEP acceptance limit (0.5 g/L)",
       x = "Time (h)", y = "Predicted - offline (g/L)")
print(p2)
ggsave(here::here("figures", "pls_test_residuals_time.png"), p2, width = 10, height = 8, dpi = 150)

p3 <- ggplot(ew, aes(time)) +
  geom_vline(xintercept = 90.2, linetype = 2, colour = col_ref) +
  geom_line(aes(y = P_sim, colour = "Simulated P (truth)")) +
  geom_line(aes(y = pred, colour = "PLS prediction"), alpha = 0.8) +
  facet_wrap(~ batch, scales = "free_y", ncol = 5) +
  scale_colour_manual(values = c("Simulated P (truth)" = col_ref,
                                 "PLS prediction" = col_strat[["apc_raman"]]), name = NULL) +
  labs(title = "IndPenSim (simulated): PLS predictions through the 90 h event, every 0.2 h",
       subtitle = "Dashed = aeration step at 90.2 h", x = "Time (h)", y = "Penicillin (g/L)")
print(p3)
ggsave(here::here("figures", "pls_event_window.png"), p3, width = 12, height = 6, dpi = 150)
