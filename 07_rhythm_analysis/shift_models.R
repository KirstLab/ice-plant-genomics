suppressPackageStartupMessages({
  library(edgeR)
  library(data.table)
  library(DESeq2)
  library(foreach)
  library(doParallel)
  library(dryR)
})

wrap12 <- function(h) ((h + 12) %% 24) - 12
amp_l2 <- function(a, b) 2 * sqrt(a^2 + b^2) / log(2)
peakZT <- function(a, b) (atan2(b, a) * 24 / (2 * pi)) %% 24

read_mat <- function(p) {
  x <- read.delim(p, check.names = FALSE, row.names = 1)
  as.matrix(x[, -1])
}

collapse_groups <- function(cts, len, groups) {
  if (is.null(groups) || !nrow(groups)) return(list(cts = cts, len = len))
  g <- setNames(groups$group_id, groups$gene_id)
  id <- ifelse(rownames(cts) %in% names(g), g[rownames(cts)], rownames(cts))
  C <- rowsum(cts, id, reorder = FALSE)
  W <- rowsum(cts * len, id, reorder = FALSE)
  N <- rowsum(len, id, reorder = FALSE) / as.vector(table(id)[unique(id)])
  L <- ifelse(C > 0, W / pmax(C, 1e-12), N)
  list(cts = C, len = L)
}

prep_dge <- function(cts, len, meta) {
  cell <- factor(paste0(meta$cond, "_ZT", meta$ZT))
  keep <- filterByExpr(DGEList(cts, group = cell), group = cell)
  cts <- cts[keep, ]
  len <- len[keep, ]
  normMat <- len / exp(rowMeans(log(len)))
  normCts <- cts / normMat
  eff.lib <- normLibSizes(normCts) * colSums(normCts)
  normMat <- log(sweep(normMat, 2, eff.lib, "*"))
  y <- scaleOffset(DGEList(cts, group = cell), normMat)
  list(y = y, keep = keep, cell = cell)
}

cos_design <- function(meta) {
  w <- 2 * pi * meta$ZT / 24
  C <- as.numeric(meta$cond == "C3")
  S <- 1 - C
  cbind(C = C, S = S, C_cos = C * cos(w), C_sin = C * sin(w), S_cos = S * cos(w), S_sin = S * sin(w))
}

nested_test <- function(fitCell, cell, Xsub) {
  lv <- levels(cell)
  Ccell <- Xsub[match(lv, as.character(cell)), , drop = FALSE]
  chk <- sapply(seq_along(lv), function(i) max(abs(sweep(Xsub[cell == lv[i], , drop = FALSE], 2, Ccell[i, ]))))
  stopifnot(all(chk < 1e-12))
  L <- MASS::Null(Ccell)
  r <- topTags(glmQLFTest(fitCell, contrast = L), n = Inf, sort.by = "none")$table
  list(p = r$PValue, FDR = r$FDR, df = ncol(L))
}

shift_fit <- function(y, meta, nsim = 2000, seed = 1) {
  cell <- factor(paste0(meta$cond, "_ZT", meta$ZT))
  Xcell <- model.matrix(~0 + cell)
  y <- estimateDisp(y, Xcell, robust = TRUE)
  X <- cos_design(meta)
  fit <- glmQLFit(y, X, robust = TRUE)
  fitCell <- glmQLFit(y, Xcell, robust = TRUE)
  tab <- function(r) topTags(r, n = Inf, sort.by = "none")$table[, c("F", "PValue", "FDR")]
  rC <- tab(glmQLFTest(fit, coef = c("C_cos", "C_sin")))
  rS <- tab(glmQLFTest(fit, coef = c("S_cos", "S_sin")))
  rD <- tab(glmQLFTest(fit, contrast = cbind(c(0, 0, -1, 0, 1, 0), c(0, 0, 0, -1, 0, 1))))
  rM <- tab(glmQLFTest(fit, contrast = c(-1, 1, 0, 0, 0, 0)))
  lof <- nested_test(fitCell, cell, X)
  shp <- nested_test(fitCell, cell, model.matrix(~factor(meta$cond) + factor(meta$ZT)))
  B <- fit$coefficients
  mu <- fit$fitted.values
  phi <- rep_len(fit$dispersion, nrow(B))
  s2 <- fit$s2.post
  set.seed(seed)
  Z <- matrix(rnorm(nsim * 6), nsim, 6)
  csd <- function(x) {
    r <- sqrt(mean(cos(2 * pi * x / 24))^2 + mean(sin(2 * pi * x / 24))^2)
    sqrt(-2 * log(r)) * 24 / (2 * pi)
  }
  G <- nrow(B)
  out <- matrix(NA_real_, G, 14)
  colnames(out) <- c("se_dM", "dM_lo", "dM_hi", "ampC3_lo", "ampC3_hi", "ampCAM_lo", "ampCAM_hi", "dA_lo", "dA_hi",
                     "phaseC3_sd", "phaseCAM_sd", "dphi_sd", "dphi_lo", "dphi_hi")
  for (g in seq_len(G)) {
    wv <- mu[g, ] / (1 + phi[g] * mu[g, ])
    R <- tryCatch(chol(s2[g] * solve(crossprod(X * sqrt(wv)))), error = function(e) NULL)
    if (is.null(R) || any(!is.finite(R)) || any(!is.finite(B[g, ]))) next
    V <- crossprod(R)
    D <- sweep(Z %*% R, 2, B[g, ], "+")
    dM <- (D[, 2] - D[, 1]) / log(2)
    aC <- amp_l2(D[, 3], D[, 4])
    aS <- amp_l2(D[, 5], D[, 6])
    pC <- peakZT(D[, 3], D[, 4])
    pS <- peakZT(D[, 5], D[, 6])
    pC0 <- peakZT(B[g, 3], B[g, 4])
    pS0 <- peakZT(B[g, 5], B[g, 6])
    dphi0 <- wrap12(pS0 - pC0)
    dd <- wrap12(wrap12(pS - pC) - dphi0)
    out[g, ] <- c(sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2]) / log(2), quantile(dM, c(.025, .975)),
                  quantile(aC, c(.025, .975)), quantile(aS, c(.025, .975)), quantile(log2(aS / aC), c(.025, .975)),
                  csd(wrap12(pC - pC0)), csd(wrap12(pS - pS0)), csd(dd), dphi0 + quantile(dd, c(.025, .975)))
  }
  res <- data.frame(gene_id = rownames(B),
    mesor_C3_log2cpm = (B[, "C"] + log(1e6)) / log(2), mesor_CAM_log2cpm = (B[, "S"] + log(1e6)) / log(2),
    dM_log2 = (B[, "S"] - B[, "C"]) / log(2),
    amp_C3_log2 = amp_l2(B[, "C_cos"], B[, "C_sin"]), amp_CAM_log2 = amp_l2(B[, "S_cos"], B[, "S_sin"]),
    peak_C3 = peakZT(B[, "C_cos"], B[, "C_sin"]), peak_CAM = peakZT(B[, "S_cos"], B[, "S_sin"]),
    rhythm_C3_p = rC$PValue, rhythm_C3_FDR = rC$FDR, rhythm_CAM_p = rS$PValue, rhythm_CAM_FDR = rS$FDR,
    diffrhythm_p = rD$PValue, diffrhythm_FDR = rD$FDR, dM_p = rM$PValue, dM_FDR = rM$FDR,
    shape_p = shp$p, shape_FDR = shp$FDR, lackfit_p = lof$p, lackfit_FDR = lof$FDR,
    out, check.names = FALSE)
  res$dA_log2 <- log2(res$amp_CAM_log2 / res$amp_C3_log2)
  res$dphi_h <- wrap12(res$peak_CAM - res$peak_C3)
  res$cosinor_adequate <- res$lackfit_FDR >= 0.05
  res$min_cell_cpm <- apply(exp(fitCell$coefficients) * 1e6, 1, min)
  res$MDE_dM_log2 <- 2.8 * res$se_dM
  res$MDE_dphi_h <- 2.8 * res$dphi_sd
  list(res = res, fit = fit, y = y, df = c(lackfit = lof$df, shape = shp$df))
}

DRY_LABELS <- c("1" = "arrhythmic", "2" = "rhythmic C3 only", "3" = "rhythmic CAM only",
                "4" = "rhythmic both, same", "5" = "rhythmic both, different")

run_dry <- function(cts_keep, meta, ncores) {
  d <- dryR::dryseq(countData = round(cts_keep), group = ifelse(meta$cond == "C3", "C3", "CAM"),
                    time = meta$ZT, sample_name = meta$sample, n.cores = ncores)
  r <- d$results
  data.frame(gene_id = rownames(r), dry_model = r$chosen_model, dry_class = DRY_LABELS[as.character(r$chosen_model)],
             dry_BICW = r$chosen_model_BICW, dry_mean_model = r$chosen_model_mean,
             dry_mean_BICW = r$chosen_model_mean_BICW, stringsAsFactors = FALSE)
}

run_species <- function(cts, len, meta, groups = NULL, dry = TRUE, ncores = 2) {
  cl <- collapse_groups(cts[, meta$sample], len[, meta$sample], groups)
  P <- prep_dge(cl$cts, cl$len, meta)
  S <- shift_fit(P$y, meta)
  if (dry) {
    D <- run_dry(round(cl$cts[S$res$gene_id, meta$sample]), meta, ncores)
    S$res <- merge(S$res, D, by = "gene_id", all.x = TRUE, sort = FALSE)
  }
  S
}
