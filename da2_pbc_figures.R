# Paper tables and figures for the PBC example (no new model fitting)
# Input: pbc_output/ from da2_realdata_pbc.R, and survival::pbcseq for the data plot
# Output: pbc_output/paper/ (tables tab_*.tex, figures as PDF and PNG)

# libraries
library(survival)

# parameters
in_dir <- "pbc_output"
out_dir <- file.path(in_dir, "paper")
dir.create(out_dir, showWarnings = FALSE)
methods <- c("WLS-ALASSO", "SVD-ALASSO", "lmmlasso", "splmm")
pch_m <- c(19, 2, 3, 4)
n_traj <- 40                     # patients shown in the trajectory panel
min_freq <- 0.5                  # covariates shown in Figure 5: selected by a method or WLS frequency >= min_freq
seed <- 2026

# data
coef <- read.csv(file.path(in_dir, "pbc_all_coefficients.csv"), check.names = FALSE)
names(coef) <- gsub(".", "-", names(coef), fixed = TRUE)
summ <- read.csv(file.path(in_dir, "pbc_methods.csv"))
cv <- read.csv(file.path(in_dir, "pbc_cv.csv"))
pv <- read.csv(file.path(in_dir, "pbc_patient_var.csv"))
methods <- methods[methods %in% names(coef)]
pch_m <- pch_m[seq_along(methods)]

# functions
lab_map <- c(albumin = "albumin", log_alk = "log(alk.phos)", log_ast = "log(ast)", log_platelet = "log(platelet)",
             log_protime = "log(protime)", ascites = "ascites", hepato = "hepato", spiders = "spiders", edema = "edema")
pretty_lab <- function(v) {
  sapply(strsplit(v, " x "), function(z) paste(lab_map[z], collapse = " × "))
}
save_fig <- function(name, fun, w, h) {
  pdf(file.path(out_dir, paste0(name, ".pdf")), width = w, height = h); fun(); dev.off()
  png(file.path(out_dir, paste0(name, ".png")), width = w, height = h, units = "in", res = 300); fun(); dev.off()
}
legend_row <- function(labels, ...) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = labels, horiz = TRUE, text.width = strwidth(labels, cex = 0.8) + strwidth("MM", cex = 0.8),
         bty = "n", cex = 0.8, x.intersp = 0.8, ...)
}
write_tex_table <- function(df, file, caption, label) {
  lines <- c("\\begin{table}[ht]", "\\centering", "\\small",
             paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
             paste0("\\begin{tabular}{l", paste(rep("r", ncol(df) - 1), collapse = ""), "}"), "\\toprule",
             paste(paste(names(df), collapse = " & "), "\\\\"), "\\midrule")
  for (i in 1:nrow(df)) lines <- c(lines, paste(paste(df[i, ], collapse = " & "), "\\\\"))
  writeLines(c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file)
}

# Figure 4: (a) log bilirubin trajectories, (b) estimated patient-level residual variances
d <- survival::pbcseq
d$time <- d$day / 365.25
set.seed(seed)
ids <- sample(unique(d$id), n_traj)
fig4 <- function() {
  par(mfrow = c(1, 2), mar = c(4, 4, 1.6, 0.6), mgp = c(2.3, 0.6, 0))
  plot(NA, xlim = range(d$time), ylim = range(log(d$bili)), xlab = "Years since enrolment", ylab = "log(bilirubin)",
       las = 1, cex.axis = 0.8, main = "(a)", cex.main = 0.9, font.main = 1)
  for (i in ids) { di <- d[d$id == i, ]; lines(di$time, log(di$bili), col = "gray40") }
  v <- log10(pv$sigma2)
  hist(v, breaks = 30, main = "(b)", cex.main = 0.9, font.main = 1, xlab = expression(log[10]~hat(sigma)[i]^2),
       ylab = "Number of patients", col = "gray85", border = "gray40", las = 1, cex.axis = 0.8)
  abline(v = quantile(v, c(0.1, 0.9)), lty = 2)
}
save_fig("fig4_pbc_data", fig4, 7, 3.2)

# Figure 5: selection grid (filled cell = selected, value = estimate) and bootstrap selection frequencies
est <- as.matrix(coef[, methods, drop = FALSE])
show <- which(rowSums(est != 0, na.rm = TRUE) > 0 | coef$freq_wls >= min_freq)
show <- show[order(coef$freq_wls[show])]
labs <- pretty_lab(coef$covariate[show])
fig5 <- function() {
  k <- length(show); nm <- length(methods)
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), widths = c(1.7, 1), heights = c(1, 0.07))
  par(mar = c(3.6, 11, 2.2, 0.6), mgp = c(2.3, 0.6, 0))
  plot(NA, xlim = c(0.5, nm + 0.5), ylim = c(0.5, k + 0.5), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  for (i in 1:k) for (j in 1:nm) {
    b <- est[show[i], j]
    sel <- !is.na(b) && b != 0
    rect(j - 0.5, i - 0.5, j + 0.5, i + 0.5, col = if (sel) "gray80" else "white", border = "gray60")
    if (sel) text(j, i, if (abs(b) < 5e-4) "< 0.001" else sprintf("%.3f", b), cex = 0.62)
  }
  axis(2, at = 1:k, labels = labs, las = 1, cex.axis = 0.7, tick = FALSE, line = -0.2)
  mtext(methods, side = 3, at = 1:nm, line = 0.3, cex = 0.5)
  par(mar = c(3.6, 0.6, 2.2, 0.6))
  plot(NA, xlim = c(0, 1), ylim = c(0.5, k + 0.5), xaxs = "i", yaxs = "i", yaxt = "n", bty = "n",
       xlab = "Bootstrap selection frequency", ylab = "", cex.axis = 0.75, cex.lab = 0.8)
  abline(v = c(0.5, 1), col = "gray85")
  rect(0, 1:k - 0.4, coef$freq_wls[show], 1:k, col = "black", border = NA)
  rect(0, 1:k, coef$freq_svd[show], 1:k + 0.4, col = "gray70", border = NA)
  legend_row(c("WLS-ALASSO", "SVD-ALASSO"), pch = 15, pt.cex = 1.4, col = c("black", "gray70"))
}
save_fig("fig5_pbc_coef", fig5, 7.5, 0.22 * length(show) + 1.2)

# Figure 6: cross-validated prediction errors on the held-out patients, by fold
cv$method <- factor(cv$method, levels = methods)
fig6 <- function() {
  par(mfrow = c(1, 2), mar = c(6.5, 4.2, 1.6, 0.6), mgp = c(2.6, 0.6, 0))
  for (crit in c("MSPE", "MedPE")) {
    M <- tapply(cv[[crit]], list(cv$fold, cv$method), mean)
    M <- M[, colSums(!is.na(M)) > 0, drop = FALSE]
    plot(NA, xlim = c(0.6, ncol(M) + 0.4), ylim = range(M, na.rm = TRUE), xaxt = "n", xlab = "",
         ylab = if (crit == "MSPE") "Mean squared prediction error" else "Median patient-level error",
         las = 1, cex.axis = 0.8)
    axis(1, at = 1:ncol(M), labels = colnames(M), cex.axis = 0.75, las = 2)
    for (f in 1:nrow(M)) lines(1:ncol(M), M[f, ], col = "gray60", type = "b", pch = 19, cex = 0.6)
    points(1:ncol(M), colMeans(M, na.rm = TRUE), pch = 95, cex = 3)
  }
}
save_fig("fig6_pbc_cv", fig6, 7, 3.6)

# tables
sm <- summ[match(methods, summ$method), ]
write_tex_table(data.frame(Method = sm$method, Selected = sm$selected, MSPE = sprintf("%.4f", sm$MSPE),
                           MedPE = sprintf("%.4f", sm$MedPE), `CV size` = sprintf("%.1f", sm$size),
                           Time = sprintf("%.1f", sm$time), check.names = FALSE),
                file.path(out_dir, "tab_pbc_methods.tex"),
                "PBC data: number of selected covariates, cross-validated prediction errors, average model size in the folds and computing time in seconds.",
                "tab:pbc_methods")
o <- rev(show)
tab <- data.frame(Covariate = labs[match(o, show)])
for (mname in methods) tab[[mname]] <- ifelse(est[o, mname] == 0, "0", sprintf("%.3f", est[o, mname]))
tab[["Freq. WLS"]] <- sprintf("%.2f", coef$freq_wls[o]); tab[["Freq. SVD"]] <- sprintf("%.2f", coef$freq_svd[o])
write_tex_table(tab, file.path(out_dir, "tab_pbc_coef.tex"),
                "PBC data: estimates (standardized covariates) and bootstrap selection frequencies.", "tab:pbc_coef")

cat("Saved in", normalizePath(out_dir), "\n"); print(list.files(out_dir))
