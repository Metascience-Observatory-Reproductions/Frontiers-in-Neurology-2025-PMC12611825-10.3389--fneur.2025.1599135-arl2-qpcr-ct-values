# Regenerate the RT-qPCR sheet of Supplementary Table_4.xlsx (PMC12611825) with R's set.seed(123).
# Base R only; exits non-zero on any mismatch. Columns are addressed by position:
# 3 = Target Gene Ct, 4 = GAPDH Ct, 8 = 2^-ddCt.
pub <- read.csv("Frontiers-in-Neurology-2025-PMC12611825-10.3389--fneur.2025.1599135-arl2-qpcr-ct-values.csv",
                encoding = "UTF-8", stringsAsFactors = FALSE, check.names = FALSE)
tol <- 1e-12

set.seed(123)
invisible(rnorm(378))                  # draws 0-377: not visible in the sheet
fc_sd     <- rnorm(18, 1.2, 0.24)      # 2^-ddCt, SD group
fc_stroke <- rnorm(18, 1.5, 0.35)      # 2^-ddCt, Stroke group
fc_sds    <- rnorm(18, 2.1, 0.29)      # 2^-ddCt, SD+Stroke group
invisible(rnorm(18))                   # draws 432-449: not visible in the sheet
gapdh     <- rnorm(72, 19.10726, 0.42)             # GAPDH Ct, 4 groups x 18
target    <- rnorm(72, 35.7867431640625, 0.28)     # Target Gene Ct, 4 groups x 18

fold <- c(fc_sd, fc_stroke, fc_sds)
hit_t <- sum(abs(pub[[3]] - target) <= tol)
hit_g <- sum(abs(pub[[4]] - gapdh) <= tol)
hit_f <- sum(abs(pub[[8]][19:72] - fold) <= tol)
cat(sprintf("Target Gene Ct: %d of 72 reproduced\n", hit_t))
cat(sprintf("GAPDH Ct: %d of 72 reproduced\n", hit_g))
cat(sprintf("2^-ddCt (SD, Stroke, SD+Stroke): %d of 54 reproduced\n", hit_f))

# derived columns
dct_ctrl <- target[1:18] - gapdh[1:18]
mean_dct <- mean(dct_ctrl)
ddct <- round(-log2(fold), 6)
dct  <- round(ddct + as.numeric(pub[[6]][18]), 6)
hit_d <- sum(abs(pub[[5]][1:18] - dct_ctrl) <= tol) + sum(pub[[5]][19:72] == dct) +
         sum(pub[[7]][19:72] == ddct) + (abs(as.numeric(pub[[6]][18]) - mean_dct) <= tol)
cat(sprintf("derived dCt, ddCt, Mean dCt: %d of 127 follow\n", hit_d))

ok <- hit_t + hit_g + hit_f
n <- 198
cat(sprintf("\n%d of %d drawn values reproduced in R; %d of 127 derived values follow.\n", ok, n, hit_d))
quit(status = if (ok == n && hit_d == 127) 0 else 1)
