# 13_raman_load.R
# M3.1: Raman spectra at the offline penicillin samples, preprocessed with a
# Savitzky-Golay first derivative. Output feeds the PLS model (14_).
# SNV was pre-registered but dropped on Nov 22 after training-only CV (14a_):
# it removes concentration information here. See docs/m3_decisions.md #4.
# Data: IndPenSim (simulated), Goldrick et al., Mendeley Data, DOI 10.17632/pdnjz7zz5x.2
#
# Memory: the raw file is ~2.5 GB and 2,200 of its columns are Raman. awk keeps
# only the ~2,060 rows with an offline penicillin value before R reads them, so
# the full file never sits in memory (8 GB Mac). Needs awk (macOS / Linux).

library(data.table)
library(prospectr)
library(ggplot2)
source(here::here("R", "theme_portfolio.R"))

f   <- here::here("data", "raw", "100_Batches_IndPenSim_V3.csv")
hdr <- suppressWarnings(names(fread(f, nrows = 0)))  # malformed header, see 01_

# Same header fix as 01_: names 34-36 are one column (PAT_ref)
raman_cols <- hdr[40:2239]                            # "2400" ... "201" (cm^-1)
stopifnot(length(raman_cols) == 2200, !anyNA(suppressWarnings(as.numeric(raman_cols))))
all_names <- c(hdr[1:33], "PAT_ref", hdr[37:39], raman_cols)

p_off <- "Offline Penicillin concentration(P_offline:P(g L^{-1}))"
p_on  <- "Penicillin concentration(P:g/L)"
stopifnot(hdr[27] == p_off)                           # awk filters on column 27

# ---- Load: offline-sample rows only ----------------------------------------
cmd <- sprintf("awk -F, 'NR > 1 && $27 != \"NaN\"' '%s'", f)
raw <- fread(cmd = cmd, header = FALSE)
stopifnot(ncol(raw) == length(all_names))
setnames(raw, all_names)

raw <- raw[, c("Batch ID", "Time (h)", p_on, p_off, "PAT_ref", raman_cols), with = FALSE]
setnames(raw, c("Batch ID", "Time (h)", p_on, p_off),
         c("batch", "time", "P_online", "P_offline"))

# Raman starts at 2.2 h, so the 1 h offline sample has an all-zero spectrum
zero_spec <- rowSums(abs(as.matrix(raw[, ..raman_cols]))) == 0
print(table(time_1h = raw$time == 1, zero_spectrum = zero_spec))  # expect zeros only at 1 h
raw <- raw[!zero_spec]

# ---- Attach the fixed split (same file as M1/M2 and the twin) --------------
split <- fread(here::here("splits", "batch_split.csv"))
raw   <- split[, .(batch, strategy, role, disturbance_90h)][raw, on = "batch"]  # keeps raw's row order
stopifnot(!anyNA(raw$role))

print(raw[, .(n_samples = .N, n_batches = uniqueN(batch),
              P_min = round(min(P_offline), 3), P_max = round(max(P_offline), 1)),
          by = role])

# Offline vs simulated online penicillin (offline = the lab-assay analogue)
raw[, P_diff := P_offline - P_online]
print(raw[time > 30, .(n = .N, mean_diff = round(mean(P_diff), 3),
                       q05 = round(quantile(P_diff, 0.05), 3),
                       q95 = round(quantile(P_diff, 0.95), 3))])

# ---- Preprocess -------------------------------------------------------------
X_raw <- as.matrix(raw[, ..raman_cols])
wn    <- as.numeric(raman_cols)

X_snv <- standardNormalVariate(X_raw)                 # shown in the figure only (rejected, #4)
X_pp  <- savitzkyGolay(X_raw, m = 1, p = 2, w = 15)   # loses 7 points at each end
wn_pp <- as.numeric(colnames(X_pp))

# ---- Look before deciding the spectral range --------------------------------
one <- raw[role == "train", batch][1]
idx <- which(raw$batch == one)
long <- rbindlist(list(
  data.table(step = "1 Raw", sample = rep(idx, length(wn)),
             wn = rep(wn, each = length(idx)), value = c(X_raw[idx, ])),
  data.table(step = "2 SNV (not used: removes concentration information)", sample = rep(idx, length(wn)),
             wn = rep(wn, each = length(idx)), value = c(X_snv[idx, ])),
  data.table(step = "3 SG 1st derivative (used)", sample = rep(idx, length(wn_pp)),
             wn = rep(wn_pp, each = length(idx)), value = c(X_pp[idx, ]))
))
long[, P_offline := raw$P_offline[sample]]

p <- ggplot(long, aes(wn, value, group = sample, colour = P_offline)) +
  geom_line(linewidth = 0.3) +
  facet_wrap(~ step, ncol = 1, scales = "free_y") +
  scale_x_reverse() +
  scale_colour_gradient(low = col_ref, high = col_strat[["apc_raman"]], name = "Offline P (g/L)") +
  labs(title = sprintf("IndPenSim (simulated): Raman spectra of batch %d at the offline samples", one),
       x = expression("Raman shift (cm"^-1*")"), y = NULL)
print(p)
ggsave(here::here("figures", "raman_preprocessing.png"), p, width = 10, height = 8, dpi = 150)

# Where does the signal track penicillin? Correlation per wavenumber, training batches
tr <- raw$role == "train"
r_pp <- data.table(wn = wn_pp, r = as.numeric(cor(X_pp[tr, ], raw$P_offline[tr])))
p2 <- ggplot(r_pp, aes(wn, r)) +
  geom_line(colour = col_strat[["recipe"]]) +
  scale_x_reverse() +
  labs(title = "IndPenSim (simulated): correlation of preprocessed spectrum with offline penicillin",
       subtitle = "Training batches only", x = expression("Raman shift (cm"^-1*")"), y = "r")
print(p2)
ggsave(here::here("figures", "raman_corr_penicillin.png"), p2, width = 10, height = 4, dpi = 150)

# ---- Save (data/ is git-ignored) --------------------------------------------
saveRDS(list(meta  = raw[, .(batch, time, strategy, role, disturbance_90h, PAT_ref,
                             P_offline, P_online)],
             X_raw = X_raw, wn_raw = wn,
             X_pp  = X_pp,  wn_pp  = wn_pp,
             pp    = list(snv = FALSE, sg_deriv = 1, sg_poly = 2, sg_window = 15)),
        here::here("data", "processed", "raman_offline.rds"))
