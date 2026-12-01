# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Amir H. Amanzadi

# Regenerate the SuSiE-RSS and coloc-SuSiE golden fixtures (maintainers only).
#   Rscript scripts/golden/make_susie_golden.R      (needs susieR 0.14.2, coloc 5.2.3, jsonlite)
# Writes tests/golden/susie_ld.bin.gz (upper triangle of R by column, float64 little-endian)
# and tests/golden/susie_expected.json.gz (z-scores, n and the reference outputs).
# Genotypes are simulated here and never stored: only the LD matrix and z-scores are kept.
suppressPackageStartupMessages({library(susieR); library(coloc); library(jsonlite)})
stopifnot(packageVersion("susieR") == "0.14.2", packageVersion("coloc") == "5.2.3")
g <- "tests/golden"
set.seed(20261201)

# --- simulated region: 300 variants in 6 LD blocks, 1000 individuals --------------------------
n <- 1000; p <- 300
sim_hap <- function(n) {
  H <- matrix(0, n, p)
  for (b in 0:5) {
    idx <- b * 50 + 1:50
    rho <- runif(1, 0.95, 0.995)
    Zl <- matrix(0, n, 50); Zl[, 1] <- rnorm(n)
    for (j in 2:50) Zl[, j] <- rho * Zl[, j - 1] + sqrt(1 - rho^2) * rnorm(n)
    H[, idx] <- Zl
  }
  H
}
maf <- runif(p, 0.05, 0.5)
side <- sample(c(-1, 1), p, replace = TRUE)
geno <- function() {
  h1 <- sim_hap(n); h2 <- sim_hap(n)
  thr <- qnorm(1 - maf)
  (sweep(h1 * rep(side, each = n), 2, thr, ">")) + (sweep(h2 * rep(side, each = n), 2, thr, ">"))
}
X <- geno() * 1.0
stopifnot(all(apply(X, 2, sd) > 0))
R <- cor(X)

zscores <- function(y) { s <- univariate_regression(X, y); s$betahat / s$sebetahat }
causal1 <- c(20, 75, 210); b1 <- c(0.5, -0.45, 0.4)
y1 <- drop(X[, causal1] %*% b1) + rnorm(n)
causal2 <- c(20, 160); b2 <- c(0.45, 0.4)
y2 <- drop(X[, causal2] %*% b2) + rnorm(n)
y0 <- rnorm(n)
z1 <- zscores(y1); z2 <- zscores(y2); z0 <- zscores(y0)
# flip the allele of the strongest non-causal variant in high LD with a causal one
cand <- setdiff(which(apply(abs(R[, causal1]), 1, max) > 0.6), causal1)
flip <- cand[which.max(abs(z1[cand]))]
zflip <- z1; zflip[flip] <- -zflip[flip]

fit_out <- function(f) {
  s <- f$sets
  list(alpha = f$alpha, mu = f$mu, mu2 = f$mu2, lbf = f$lbf, lbf_variable = f$lbf_variable,
       KL = f$KL, V = f$V, elbo = f$elbo, niter = f$niter, converged = f$converged, pip = f$pip,
       sigma2 = f$sigma2,
       cs = if (is.null(s$cs)) list() else unname(lapply(s$cs, as.integer)),
       cs_index = if (is.null(s$cs_index)) integer(0) else as.integer(s$cs_index),
       purity = if (is.null(s$purity)) list() else unname(as.list(as.data.frame(t(as.matrix(s$purity))))))
}
out <- list(versions = list(R = R.version.string, susieR = as.character(packageVersion("susieR")),
                            coloc = as.character(packageVersion("coloc")),
                            jsonlite = as.character(packageVersion("jsonlite")),
                            Rfast = requireNamespace("Rfast", quietly = TRUE)),
            n = n, p = p, z1 = z1, z2 = z2, z0 = z0, zflip = zflip, flip_id = flip,
            causal1 = causal1, causal2 = causal2)
fd <- susie_rss(z1, R, n = n)
out$default <- fit_out(fd)
out$em <- fit_out(susie_rss(z1, R, n = n, estimate_prior_method = "EM"))
out$L3 <- fit_out(susie_rss(z1, R, n = n, L = 3))
out$null <- fit_out(susie_rss(z0, R, n = n))
out$flip <- fit_out(susie_rss(zflip, R, n = n))
out$nullweight <- fit_out(susie_rss(z1, R, n = n, null_weight = 0.1))
out$trait2 <- fit_out(susie_rss(z2, R, n = n))

# diagnostics
out$lambda_default <- estimate_s_rss(z1, R, n = n)
out$lambda_flip <- estimate_s_rss(zflip, R, n = n)
kd <- kriging_rss(z1, R, n = n)$conditional_dist
kf <- kriging_rss(zflip, R, n = n)$conditional_dist
out$kriging_default <- as.list(kd)
out$kriging_flip <- as.list(kf)

# coloc-SuSiE: coloc 5.2.3 defaults p1 = p2 = 1e-4, p12 = 5e-6
snp <- sprintf("v%03d", 1:p)
dimnames(R) <- list(snp, snp)
s1 <- annotate_susie(fd, snp, R)
s2 <- annotate_susie(susie_rss(z2, R, n = n), snp, R)
cs <- coloc.susie(s1, s2)
out$coloc_susie <- as.list(as.data.frame(cs$summary))
out$coloc_susie_snp_pp_h4 <- as.list(as.data.frame(cs$results)[, -1, drop = FALSE])

con <- gzcon(file(file.path(g, "susie_expected.json.gz"), "wb"))
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA, matrix = "rowmajor"), con)
close(con)
con <- gzfile(file.path(g, "susie_ld.bin.gz"), "wb")
# column-major upper triangle = numpy's row-major lower triangle (np.tril_indices)
writeBin(unname(R[upper.tri(R, diag = TRUE)]), con, size = 8, endian = "little")
close(con)
cat("ok\n")
