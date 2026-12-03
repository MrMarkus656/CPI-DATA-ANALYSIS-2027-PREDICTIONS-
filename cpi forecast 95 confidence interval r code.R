# ------------------------------------------------------------------
# CPI-U forecast: AR(p) on monthly log changes + residual bootstrap
# Base R only (no packages needed)
# Input : us_cpi_u_2021-11_to_2026-10.csv  (from the earlier step)
# ------------------------------------------------------------------
set.seed(42)

# 1. Load data -------------------------------------------------------
df <- read.csv("us_cpi_u_2021-11_to_2026-10.csv")
df$date <- as.Date(paste0(df$date, "-01"))
cpi <- df$cpi_u_index_nsa_1982_84_100          # Oct 2025 is NA

# 2. Fill the missing Oct 2025 (for model fitting only) --------------
logc   <- log(cpi)
idx    <- seq_along(logc)
logc_i <- approx(idx, logc, xout = idx)$y      # linear interpolation in logs
cpi_i  <- exp(logc_i)

# 3. Monthly inflation: log change x 100 (approx. % change) ----------
dy <- diff(logc_i) * 100

# 4. AR(p) fitted by ordinary least squares --------------------------
#    dy_t = c + phi_1*dy_{t-1} + ... + phi_p*dy_{t-p} + e_t
fit_ar <- function(dy, p) {
  n <- length(dy)
  Y <- dy[(p + 1):n]
  X <- cbind(1, sapply(1:p, function(k) dy[(p + 1 - k):(n - k)]))
  b <- as.numeric(solve(t(X) %*% X, t(X) %*% Y))
  r <- as.numeric(Y - X %*% b)
  aic <- length(Y) * log(sum(r^2) / length(Y)) + 2 * (p + 1)
  list(b = b, r = r, aic = aic)
}

# 5. Choose p (1-3) by AIC on a COMMON sample so models are comparable
aics <- sapply(1:3, function(p) fit_ar(dy[4:length(dy)], p)$aic)
p    <- which.min(aics)
fit  <- fit_ar(dy, p)
b    <- fit$b
cat("AIC by order:", round(aics, 2), "-> chosen p =", p, "\n")
cat("Coefficients (c, phi_1..phi_p):", round(b, 3), "\n")
cat("Residual SD:", round(sd(fit$r), 3), "\n")

# 6. Point forecast (shocks set to zero) -----------------------------
H <- 14                                        # Nov 2026 ... Dec 2027
forecast_path <- function(coefs, start_hist, H, shocks = rep(0, H)) {
  hist <- start_hist; out <- numeric(H)
  for (h in 1:H) {
    nxt <- coefs[1] + sum(coefs[2:(p + 1)] * rev(tail(hist, p))) + shocks[h]
    hist <- c(hist, nxt); out[h] <- nxt
  }
  out
}
last_cpi <- tail(cpi_i, 1)
pt_dy    <- forecast_path(b, tail(dy, p), H)
pt_path  <- last_cpi * exp(cumsum(pt_dy) / 100)

# 7. Residual bootstrap (parameter + shock uncertainty) --------------
B    <- 5000
sims <- matrix(NA_real_, B, H)
for (i in 1:B) {
  # (a) simulate a pseudo-history from the fitted model, refit it
  rb <- sample(fit$r, length(dy) - p, replace = TRUE)
  d  <- dy[1:p]
  for (t in (p + 1):length(dy))
    d[t] <- b[1] + sum(b[2:(p + 1)] * d[(t - 1):(t - p)]) + rb[t - p]
  bb <- fit_ar(d, p)$b
  # (b) forecast from the REAL last observations with fresh shocks
  sims[i, ] <- forecast_path(bb, tail(dy, p), H, sample(fit$r, H, replace = TRUE))
}
paths <- last_cpi * exp(t(apply(sims, 1, cumsum)) / 100)   # B x H index paths

fdates <- seq(as.Date("2026-11-01"), by = "month", length.out = H)
mo <- data.frame(date = fdates, forecast = pt_path,
                 lo95 = apply(paths, 2, quantile, 0.025),
                 hi95 = apply(paths, 2, quantile, 0.975))

# 8. Quarterly averages: average the 3 monthly index values ----------
oct26 <- tail(cpi[!is.na(cpi)], 1)             # last actual (Oct 2026)
q_cols <- list("2027Q1" = 3:5, "2027Q2" = 6:8, "2027Q3" = 9:11, "2027Q4" = 12:14)
q_sim  <- lapply(q_cols, function(j) rowMeans(paths[, j]))
q_sim  <- c(list("2026Q4" = (oct26 + paths[, 1] + paths[, 2]) / 3), q_sim)
q_pt   <- c((oct26 + pt_path[1] + pt_path[2]) / 3,
            sapply(q_cols, function(j) mean(pt_path[j])))
Q <- data.frame(quarter = names(q_sim),
                forecast_avg_cpi = as.numeric(q_pt),
                lo95 = sapply(q_sim, quantile, 0.025),
                hi95 = sapply(q_sim, quantile, 0.975), row.names = NULL)
print(round(Q[, -1], 1)); print(Q$quarter)
write.csv(Q, "cpi_quarterly_forecast_R.csv", row.names = FALSE)

# 9. Plot ------------------------------------------------------------
png("cpi_forecast_plot_R.png", width = 1400, height = 700, res = 140)
xlim <- as.Date(c("2021-11-01", "2027-12-31"))
plot(df$date, cpi, type = "l", lwd = 2, col = "#1f3b73", xlim = xlim,
     ylim = c(275, 370), xlab = "", ylab = "CPI-U (1982-84 = 100)",
     main = "US CPI-U: history and 4-quarter forecast (95% CI)")
grid()
polygon(c(fdates, rev(fdates)), c(mo$lo95, rev(mo$hi95)),
        col = adjustcolor("#d9622b", 0.2), border = NA)
lines(c(df$date[nrow(df)], fdates), c(oct26, mo$forecast),
      col = "#d9622b", lwd = 2, lty = 2)
qd <- as.Date(c("2027-02-15", "2027-05-15", "2027-08-15", "2027-11-15"))
qq <- Q[Q$quarter != "2026Q4", ]
arrows(qd, qq$lo95, qd, qq$hi95, angle = 90, code = 3, length = 0.05,
       col = "#7a1f1f", lwd = 1.5)
points(qd, qq$forecast_avg_cpi, pch = 18, cex = 1.4, col = "#7a1f1f")
legend("topleft", bty = "n",
       legend = c("Actual CPI-U", "Forecast path", "95% interval (monthly)",
                  "Quarterly avg +/- 95% CI"),
       col = c("#1f3b73", "#d9622b", adjustcolor("#d9622b", 0.3), "#7a1f1f"),
       lty = c(1, 2, NA, NA), pch = c(NA, NA, 15, 18), lwd = c(2, 2, NA, 1.5))
dev.off()
