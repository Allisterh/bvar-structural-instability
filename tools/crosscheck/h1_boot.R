# Cross-check of the headline H1 comparison (M2 against M1, one-month standardized CRPS)
# with R's boot::tsboot. Run from the repository root:
#   Rscript tools/crosscheck/h1_boot.R
# Reads only the committed per-origin scores and writes tools/crosscheck/h1_boot.csv.
library(boot)
s <- read.csv("results/full_13f8af14f25e/scores.csv")
s <- s[s$horizon == 1 & s$definition == "final", ]
a <- aggregate(standardized_crps ~ vintage + model, s, mean)
m1 <- a[a$model == "M1", ]; m2 <- a[a$model == "M2", ]
z <- merge(m2, m1, by = "vintage", suffixes = c("_m2", "_m1"))
z <- z[order(z$vintage), ]
d <- z$standardized_crps_m2 - z$standardized_crps_m1

# Same design as the paper: circular moving blocks of 12 months, 1,999 replications.
set.seed(20261113)
b <- tsboot(d, function(x) mean(x), R = 1999, l = 12, sim = "fixed", endcorr = TRUE)
ci <- quantile(b$t[, 1], c(.025, .975), names = FALSE)
p <- (1 + sum(abs(b$t[, 1] - mean(d)) >= abs(mean(d)))) / (1999 + 1)

paper <- c(m1 = 0.868, m2 = 0.719, difference = -0.1486, ci_low = -0.3401, ci_high = -0.0329, p_boot = 0.056)
ours <- c(m1 = mean(z$standardized_crps_m1), m2 = mean(z$standardized_crps_m2),
          difference = mean(d), ci_low = ci[1], ci_high = ci[2], p_boot = p)
out <- data.frame(quantity = names(paper), paper = paper, boot_tsboot = round(ours, 4),
                  difference = round(ours - paper, 4), row.names = NULL)
write.csv(out, "tools/crosscheck/h1_boot.csv", row.names = FALSE)
print(out)
