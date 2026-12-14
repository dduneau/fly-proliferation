# Level of each test when the truth is a curve that k = 6 cannot represent.
# The published simulation generated its truth from a k = 6 fit, which favours k = 6 by
# construction; here the truth is the k = 10 fit to the females of the example, and both
# fitting choices are tested against it.
source("app_proliferation/prolif_core.R")
a <- read.table("app_proliferation/example_proliferation_CS_sexdim.csv", header = TRUE, sep = ";")
z <- read.table("app_proliferation/example_time0_CS_sexdim.csv", header = TRUE, sep = ";")
a <- a[a$Status == "Detected" & a$Sex == "Female", ]
d <- rbind(data.frame(time = 0, log2_load = z$log2_CFU_per_fly),
           data.frame(time = a$Time_post_injection, log2_load = a$log2_CFU_per_fly))
truth <- gam(log2_load ~ s(time, k = 10), data = d, method = "REML")
sd_t <- tapply(residuals(truth), d$time, sd)
mu <- function(t) predict(truth, data.frame(time = t))
sd_const <- sqrt(mean(residuals(truth)^2))
R <- 200; set.seed(2026); out <- NULL
for (r in seq_len(R)) {
  t <- rep(1:12, each = 8)
  x <- rbind(data.frame(time = 0, group = "A", log2_load = rnorm(8, mu(0), sd_const)),
             data.frame(time = t, group = "A", log2_load = rnorm(length(t), mu(t), sd_const)),
             data.frame(time = t, group = "B", log2_load = rnorm(length(t), mu(t), sd_const)))
  x$group <- factor(x$group, levels = c("A", "B"))
  for (k in c(10)) {
    res <- prolif_fit(x, k = k, n_sim = 2000, seed = r)
    p <- prolif_summary(res)$params
    out <- rbind(out, data.frame(k = k, smooth = res$smooth_test$p[2] < 0.05, band = nrow(res$band_excl) > 0,
                                 t(setNames(p$diff_low > 0 | p$diff_high < 0, p$key))))
  }
}
cat("\nTruth = k10 fit, CONSTANT variance.  Share of", R, "experiments called different (%):\n")
print(round(100 * aggregate(. ~ k, data = out, FUN = function(v) mean(v, na.rm = TRUE)), 1))
