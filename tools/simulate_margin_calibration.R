# What an equivalence margin on growth means, and whether it can be met.
#
# Run from the folder that holds app_proliferation/:
#   Rscript tools/simulate_margin_calibration.R
#
# Part 1 fits a logistic curve to the example female curve and reports, for a
# range of margins on growth, the difference in the maximum they allow when the
# host starts controlling at the same time, and the shift in the time to control
# they allow when the load plateaus at the same level.
# Part 2 simulates experiments from that curve to show the precision available
# at a given number of flies per time point, and the chance of detecting a
# difference in growth of a given size.

suppressMessages(source("app_proliferation/prolif_core.R"))

d  <- read.csv("app_proliferation/example_proliferation_CS_sexdim.csv", sep = ";")
t0 <- read.csv("app_proliferation/example_time0_CS_sexdim.csv", sep = ";")
lv <- c("Female", "Male")
a  <- data.frame(time = as.numeric(d$Time_post_injection),
                 group = factor(d$Sex, levels = lv),
                 log2_load = as.numeric(d$log2_CFU_per_fly))
b0 <- data.frame(time = 0, group = factor(lv[1], levels = lv),
                 log2_load = as.numeric(t0$log2_CFU_per_fly))
x  <- rbind(b0, a); x <- x[is.finite(x$log2_load), ]

res <- prolif_fit(x, k = 10, n_sim = 2000, seed = 1)
f   <- res$curves[res$curves$group == lv[1] & res$curves$panel == 1, ]

# ---- part 1: a logistic truth fitted to the example curve -------------------
fn <- function(p) sum((p[1] + (p[2] - p[1]) / (1 + exp(-p[3] * (f$time - p[4]))) - f$est)^2)
o  <- optim(c(f$est[1], max(f$est), 1, 5), fn, method = "L-BFGS-B",
            lower = c(8, 15, 0.2, 1), upper = c(14, 30, 5, 10),
            control = list(maxit = 5000, factr = 1e2))
p  <- setNames(o$par, c("f0", "K", "b", "ts"))
smax <- p["b"] * (p["K"] - p["f0"]) / 4

cat(sprintf("logistic truth: f0 %.2f  K %.2f  b %.3f  t* %.2f  max slope %.2f  RMSE %.2f\n",
            p["f0"], p["K"], p["b"], p["ts"], smax, sqrt(o$value / nrow(f))))

tc <- function(bb, KK) {                     # time at which the slope is 10% of its own maximum
  ss <- bb * (KK - p["f0"]) / 4
  g  <- function(t) { e <- exp(-bb * (t - p["ts"]))
                      bb * (KK - p["f0"]) * e / (1 + e)^2 - 0.1 * ss }
  uniroot(g, c(p["ts"] + 1e-9, p["ts"] + 60))$root
}
base_tc <- tc(p["b"], p["K"])
cat(sprintf("time to control of the truth: %.2f h\n\n", base_tc))

cat("margin on growth | maximum it allows (control time unchanged) | shift in time to control (maximum unchanged)\n")
for (ds in c(0.2, 0.25, 0.4, 0.5, 0.75, 1)) {
  dK <- 4 * ds / p["b"]
  db <- 4 * ds / (p["K"] - p["f0"])
  cat(sprintf("%15.2f | %+.2f log2 (%.1f-fold) %22s | %+.2f h\n",
              ds, dK, 2^dK, "", tc(p["b"] + db, p["K"]) - base_tc))
}
cat(sprintf("\nconsistent with a margin of 1 log2 on the maximum: %.2f doublings/h (b/4)\n\n", p["b"] / 4))

# ---- part 2: simulated experiments -----------------------------------------
sd0 <- sd(x$log2_load[x$time == 0])
sdt <- tapply(x$log2_load[x$time > 0], x$time[x$time > 0], sd)
sdf <- approxfun(as.numeric(names(sdt)), as.numeric(sdt), rule = 2)
hours <- 1:12
curve <- function(t, b, K) p["f0"] + (K - p["f0"]) / (1 + exp(-b * (t - p["ts"])))

gen <- function(n, db, dK) {
  tt <- rep(hours, each = n)
  data.frame(time = c(rep(0, 8), tt, tt),
             group = factor(c(rep("A", 8 + length(tt)), rep("B", length(tt))), levels = c("A", "B")),
             log2_load = c(rnorm(8, p["f0"], sd0),
                           rnorm(length(tt), curve(tt, p["b"], p["K"]), sdf(tt)),
                           rnorm(length(tt), curve(tt, p["b"] + db, p["K"] + dK), sdf(tt))))
}

run <- function(nrep, n, ds, scen) {
  db <- if (scen == "max_fixed")    4 * ds / (p["K"] - p["f0"]) else 0
  dK <- if (scen == "timing_fixed") 4 * ds / p["b"]             else 0
  keys <- c("growth", "lag", "onset", "control", "max")
  hw <- sig <- matrix(NA, nrep, 5, dimnames = list(NULL, keys))
  band <- logical(nrep)
  for (i in seq_len(nrep)) {
    set.seed(1000 + i)
    fit <- try(prolif_fit(gen(n, db, dK), k = 10, n_sim = 2000, seed = i), silent = TRUE)
    if (inherits(fit, "try-error")) next
    tb <- prolif_summary(fit)$params
    hw[i, ]  <- (tb$diff_high90 - tb$diff_low90) / 2
    sig[i, ] <- tb$diff_low90 > 0 | tb$diff_high90 < 0
    band[i]  <- nrow(fit$band_excl) > 0
  }
  cat(sprintf("n=%2d  growth difference %.2f  %-12s | 90%% half-width %s | detected %s | band %.0f%%\n",
              n, ds, scen,
              paste(sprintf("%s %.2f", keys, colMeans(hw, na.rm = TRUE)), collapse = " "),
              paste(sprintf("%s %.0f%%", keys, 100 * colMeans(sig, na.rm = TRUE)), collapse = " "),
              100 * mean(band, na.rm = TRUE)))
}

NREP <- 60
cat("precision under the null, by flies per time point per group\n")
for (n in c(8, 16, 32)) run(NREP, n, 0, "timing_fixed")
cat("\ndetection when growth differs and control begins at the same time\n")
for (ds in c(0.25, 0.5)) run(NREP, 8, ds, "timing_fixed")
cat("\ndetection when growth differs and the load plateaus at the same level\n")
run(NREP, 8, 0.5, "max_fixed")
