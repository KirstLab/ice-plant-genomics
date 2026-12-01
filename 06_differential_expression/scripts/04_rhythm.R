source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "common.R"))

y <- readRDS(out_rds("y_disp.rds"))
s <- y$samples
w <- 2 * pi * s$ZT / 24
isC <- as.numeric(s$condition == "C"); isS <- 1 - isC
X <- cbind(C = isC, S = isS,
           C_cos = isC * cos(w), C_sin = isC * sin(w),
           S_cos = isS * cos(w), S_sin = isS * sin(w))
fitH <- glmQLFit(y, X, robust = TRUE)
saveRDS(fitH, out_rds("fit_harmonic.rds"))

Xfull <- cbind(X,
               C_cos2 = isC * cos(2 * w), C_sin2 = isC * sin(2 * w), C_cos3 = isC * cos(3 * w),
               S_cos2 = isS * cos(2 * w), S_sin2 = isS * sin(2 * w), S_cos3 = isS * cos(3 * w))
stopifnot(qr(Xfull)$rank == 12)
fitFull <- glmQLFit(y, Xfull, robust = TRUE)

tab <- function(res) topTags(res, n = Inf, sort.by = "none")$table[, c("F", "PValue", "FDR")]
rC   <- tab(glmQLFTest(fitH, coef = c("C_cos", "C_sin")))
rS   <- tab(glmQLFTest(fitH, coef = c("S_cos", "S_sin")))
dcon <- cbind(cos = c(0, 0, -1, 0, 1, 0), sin = c(0, 0, 0, -1, 0, 1))
rD   <- tab(glmQLFTest(fitH, contrast = dcon))
rLOF <- tab(glmQLFTest(fitFull, coef = grep("2$|3$", colnames(Xfull))))

B <- fitH$coefficients
amp  <- function(a, b) 2 * sqrt(a^2 + b^2) / log(2)
peak <- function(a, b) (atan2(b, a) * 24 / (2 * pi)) %% 24
to_log2cpm <- function(v) (v + log(1e6)) / log(2)

ANN_COLS <- c("gene_id", "symbol", "description", "Mcr_id", "Mcr_class_code", "Mcr_note",
              "chrom", "start", "end", "strand", "biotype", "annotation")
out <- data.frame(
  fitH$genes[, ANN_COLS],
  mesor_C_log2cpm = to_log2cpm(B[, "C"]), mesor_S_log2cpm = to_log2cpm(B[, "S"]),
  amp_C_log2 = amp(B[, "C_cos"], B[, "C_sin"]), amp_S_log2 = amp(B[, "S_cos"], B[, "S_sin"]),
  peak_ZT_C = peak(B[, "C_cos"], B[, "C_sin"]), peak_ZT_S = peak(B[, "S_cos"], B[, "S_sin"]),
  rhythm_C_F = rC$F, rhythm_C_PValue = rC$PValue, rhythm_C_FDR = rC$FDR,
  rhythm_S_F = rS$F, rhythm_S_PValue = rS$PValue, rhythm_S_FDR = rS$FDR,
  diffrhythm_F = rD$F, diffrhythm_PValue = rD$PValue, diffrhythm_FDR = rD$FDR,
  lackfit_F = rLOF$F, lackfit_PValue = rLOF$PValue, lackfit_FDR = rLOF$FDR,
  check.names = FALSE)
out$phase_shift_h  <- wrap12(out$peak_ZT_S - out$peak_ZT_C)
out$amp_log2_ratio <- log2(out$amp_S_log2 / out$amp_C_log2)
rhyC <- out$rhythm_C_FDR < FDR_CUT; rhyS <- out$rhythm_S_FDR < FDR_CUT
out$rhythm_class <- ifelse(rhyC & rhyS, "rhythmic in both", ifelse(rhyC, "rhythmic in C only",
                    ifelse(rhyS, "rhythmic in S only", "not rhythmic")))
out$peak_ZT_C[!rhyC] <- NA; out$peak_ZT_S[!rhyS] <- NA
out$phase_shift_h[!(rhyC & rhyS)] <- NA
out$cosinor_adequate <- out$lackfit_FDR >= FDR_CUT
num <- vapply(out, is.numeric, logical(1)) & !colnames(out) %in% c("start", "end")
out[num] <- lapply(out[num], signif, 5)

saveRDS(out, out_rds("rhythm_results.rds"))
write_tsv(out[order(out$diffrhythm_PValue), ], out_table("rhythm_cosinor.tsv"))

summ <- data.frame(
  metric = c("genes tested", "rhythmic in C (FDR<0.05)", "rhythmic in S (FDR<0.05)", "rhythmic in both",
             "rhythmic in C only", "rhythmic in S only", "differential rhythm S vs C (FDR<0.05)",
             "cosinor lack-of-fit (FDR<0.05)",
             "rhythmic in both with |phase shift| >= 4 h"),
  n = c(nrow(out), sum(rhyC), sum(rhyS), sum(rhyC & rhyS), sum(rhyC & !rhyS), sum(rhyS & !rhyC),
        sum(out$diffrhythm_FDR < FDR_CUT), sum(!out$cosinor_adequate),
        sum(abs(out$phase_shift_h) >= 4, na.rm = TRUE)))
write_tsv(summ, out_table("rhythm_summary.tsv"))
print(summ, row.names = FALSE)

ph <- rbind(data.frame(condition = "C", peak = out$peak_ZT_C), data.frame(condition = "S", peak = out$peak_ZT_S))
ph <- ph[!is.na(ph$peak), ]
ph$condition <- factor(ph$condition, levels = c("C", "S"), labels = COND_LABEL)
p <- ggplot(ph, aes(peak, fill = condition)) +
  annotate("rect", xmin = 12, xmax = 24, ymin = -Inf, ymax = Inf, fill = DARK_FILL, alpha = 0.6) +
  geom_histogram(breaks = seq(0, 24, 1), colour = INK$surface, linewidth = 0.3) +
  facet_wrap(~condition, ncol = 1) +
  scale_fill_manual(NULL, values = setNames(COND_COLS, COND_LABEL), guide = "none") +
  scale_x_continuous("Peak time of fitted 24-h rhythm (ZT, h)", breaks = seq(0, 24, 4), expand = c(0, 0)) +
  labs(y = "Rhythmic genes (FDR < 0.05)", title = "Peak-phase distribution of rhythmic genes",
       subtitle = "Shaded: dark period (ZT12-24)") +
  theme_de()
save_plot(p, "rhythm_peak_phase_histogram", 7, 5.5)

both <- out[rhyC & rhyS, ]
p <- ggplot(both, aes(peak_ZT_C, peak_ZT_S)) +
  geom_bin2d(binwidth = c(1, 1)) +
  geom_abline(slope = 1, intercept = 0, colour = INK$muted, linewidth = 0.4, linetype = 2) +
  scale_fill_gradientn("genes", colours = c("#cde2fb", "#6da7ec", "#2a78d6", "#184f95", "#0d366b")) +
  scale_x_continuous("Peak ZT, well-watered (C3)", breaks = seq(0, 24, 4), limits = c(0, 24)) +
  scale_y_continuous("Peak ZT, salt (CAM)", breaks = seq(0, 24, 4), limits = c(0, 24)) +
  coord_equal() +
  labs(title = sprintf("Peak phase in C vs S (%d genes rhythmic in both)", nrow(both))) +
  theme_de() + theme(legend.position = "right")
save_plot(p, "rhythm_phase_C_vs_S", 6.5, 5.5)
