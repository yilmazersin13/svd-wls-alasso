# Paper tables and figures from the saved simulation results (no new simulation)
# Input: sim_output/sim_summary.csv and sim_output/sim_results_raw.csv (from da2_simulation.R)
# Output: sim_output/paper/ (tables tab_*.tex, figures fig_*.pdf)

# parameters
in_dir <- "sim_output"
out_dir <- file.path(in_dir, "paper")
dir.create(out_dir, showWarnings = FALSE)
methods <- c("WLS-ALASSO", "SVD-ALASSO", "lmmlasso", "splmm", "Oracle-T")
pch_m <- c(19, 2, 3, 4, 1)
lty_m <- c(1, 2, 3, 4, 5)

# data
summ <- read.csv(file.path(in_dir, "sim_summary.csv"))
raw <- read.csv(file.path(in_dir, "sim_results_raw.csv"))
summ <- summ[summ$method %in% methods, ]
raw <- raw[raw$method %in% methods & raw$failed == 0, ]
summ$method <- factor(summ$method, levels = methods)
raw$method <- factor(raw$method, levels = methods)
summ <- summ[order(summ$cell, summ$method), ]
size_lab <- function(s) {
  d <- summ[summ$size == s, ][1, ]
  sprintf("n = %d, m = %d, p = %d", d$n, d$m, d$p)
}
sizes <- c("D1", "D2")

# functions
log_axis <- function(side, lim) {
  at <- 10^seq(floor(log10(lim[1])), ceiling(log10(lim[2])))
  axis(side, at = at, labels = formatC(at, format = "g"), las = 1, cex.axis = 0.8)
}
legend_row <- function(labels, ...) {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = labels, horiz = TRUE, text.width = strwidth(labels, cex = 0.8) + strwidth("MM", cex = 0.8),
         bty = "n", cex = 0.8, seg.len = 2.5, x.intersp = 0.5, ...)
}
write_tex_table <- function(df, file, caption, label) {
  lines <- c("\\begin{table}[ht]", "\\centering", "\\small",
             paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
             paste0("\\begin{tabular}{ll", paste(rep("r", ncol(df) - 2), collapse = ""), "}"), "\\toprule",
             paste(paste(names(df), collapse = " & "), "\\\\"), "\\midrule")
  for (i in 1:nrow(df)) {
    if (i > 1 && df[i, 1] != "") lines <- c(lines, "\\addlinespace")
    lines <- c(lines, paste(paste(df[i, ], collapse = " & "), "\\\\"))
  }
  writeLines(c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file)
}

# tables 1 and 2: heteroskedasticity settings, one per size (MSE with 4 decimals, oracle without selection columns)
scen_label <- function(d) paste0(ifelse(d$cor == "AR", "AR(1)", "CS"), ", $\\kappa=", d$kappa, "$")
for (s in sizes) {
  d <- summ[summ$size == s & summ$scen == "het", ]
  is_or <- d$method == "Oracle-T"
  tab <- data.frame(Setting = scen_label(d), Method = as.character(d$method),
                    MSE = sprintf("%.4f (%.4f)", d$MSE, d$MSE_sd),
                    Sens = ifelse(is_or, "", sprintf("%.2f", d$TPR)),
                    Spec = ifelse(is_or, "", sprintf("%.2f", d$Spec)),
                    Size = ifelse(is_or, "", sprintf("%.1f", d$Size)),
                    Time = sprintf("%.2f", d$Time), check.names = FALSE)
  tab$Setting[duplicated(tab$Setting)] <- ""
  d1 <- d[1, ]
  cap <- sprintf("Simulation results for $n=%d$, $m=%d$, $p=%d$: MSE (SD), sensitivity (Sens), specificity (Spec), model size and computing time in seconds.",
                 d1$n, d1$m, d1$p)
  write_tex_table(tab, file.path(out_dir, sprintf("tab_%s_het.tex", s)), cap, sprintf("tab:%s_het", s))
}

# table 3: additional settings (AR(1), kappa = 0.8), both sizes side by side: MSE (SD) and model size
mis_lab <- c(within = "Within-subject het.", bxcorr = "$\\mathbf{b}_i$ correlated with $\\mathbf{X}_i$",
             nonnormal = "Non-normal $\\mathbf{b}_i$, $t_3$ errors")
d1 <- summ[summ$size == "D1" & summ$scen != "het", ]
d2 <- summ[summ$size == "D2" & summ$scen != "het", ]
d2 <- d2[match(paste(d1$scen, d1$method), paste(d2$scen, d2$method)), ]
is_or <- d1$method == "Oracle-T"
tab <- data.frame(Setting = mis_lab[d1$scen], Method = as.character(d1$method),
                  MSE1 = sprintf("%.4f (%.4f)", d1$MSE, d1$MSE_sd), Size1 = ifelse(is_or, "", sprintf("%.1f", d1$Size)),
                  MSE2 = sprintf("%.4f (%.4f)", d2$MSE, d2$MSE_sd), Size2 = ifelse(is_or, "", sprintf("%.1f", d2$Size)))
tab$Setting[duplicated(tab$Setting)] <- ""
names(tab) <- c("Setting", "Method", "MSE ($p=100$)", "Size ($p=100$)", "MSE ($p=600$)", "Size ($p=600$)")
write_tex_table(tab, file.path(out_dir, "tab_mis.tex"),
                "Simulation results for the additional settings (AR(1), $\\kappa=0.8$): MSE (SD) and model size for $(n,m,p)=(200,8,100)$ and $(100,5,600)$.",
                "tab:mis")

# figure 1: MSE against kappa (AR(1) design)
fig1 <- function() {
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.13))
  for (s in sizes) {
    d <- summ[summ$size == s & summ$scen == "het" & summ$cor == "AR", ]
    lim <- range(d$MSE)
    par(mar = c(3.6, 4, 1.6, 0.6), mgp = c(2.3, 0.6, 0))
    plot(NA, xlim = c(0, 1.2), ylim = lim, log = "y", xaxt = "n", yaxt = "n",
         xlab = expression(kappa), ylab = "MSE", main = size_lab(s), cex.main = 0.85, font.main = 1)
    axis(1, at = c(0, 0.4, 0.8, 1.2), cex.axis = 0.8)
    log_axis(2, lim)
    for (k in seq_along(methods)) {
      dd <- d[d$method == methods[k], ]
      dd <- dd[order(dd$kappa), ]
      lines(dd$kappa, dd$MSE, type = "b", pch = pch_m[k], lty = lty_m[k], cex = 0.8)
    }
  }
  legend_row(methods, pch = pch_m, lty = lty_m)
}

# figure 2: MSE under the additional settings (grouped bars, log scale)
fill_m <- c("black", "gray40", "gray65", "gray85", "white")
scen_short <- c(within = "Within-subject het.", bxcorr = "b correlated with X", nonnormal = "Non-normal b, t3 errors")
scen_two <- c("Within-subject\nheteroskedasticity", "b correlated\nwith X", "Non-normal b,\nt3 errors")
fig2 <- function() {
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.13))
  for (s in sizes) {
    d <- summ[summ$size == s & summ$scen != "het", ]
    M <- tapply(d$MSE, list(factor(d$method, levels = methods), factor(d$scen, levels = names(scen_short))), mean)
    colnames(M) <- scen_short
    lim <- c(min(M) / 1.5, max(M) * 1.5)
    par(mar = c(3.2, 4, 1.6, 0.6), mgp = c(2.3, 0.6, 0))
    bp <- barplot(M, beside = TRUE, log = "y", ylim = lim, yaxt = "n", col = fill_m, ylab = "MSE",
                  names.arg = rep("", ncol(M)), main = size_lab(s), cex.main = 0.85, font.main = 1)
    axis(1, at = colMeans(bp), labels = scen_two, tick = FALSE, cex.axis = 0.75, padj = 0.6, line = -0.6)
    log_axis(2, lim)
  }
  legend_row(methods, fill = fill_m)
}

# figure 3: average number of false positives, (1 - specificity) x (p - 4), for the selection methods
sel_m <- methods[methods != "Oracle-T"]
fig3 <- function() {
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.13))
  for (s in sizes) {
    d <- summ[summ$size == s & summ$method %in% sel_m, ]
    d$setting <- ifelse(d$scen == "het", paste0(ifelse(d$cor == "AR", "AR", "CS"), ", ", d$kappa),
                        c(within = "Within", bxcorr = "b-X corr.", nonnormal = "Non-normal")[d$scen])
    M <- tapply((1 - d$Spec) * (d$p - 4), list(factor(d$method, levels = sel_m), factor(d$setting, levels = unique(d$setting))), mean)
    par(mar = c(5, 4, 1.6, 0.6), mgp = c(2.3, 0.6, 0))
    barplot(M, beside = TRUE, col = fill_m[seq_along(sel_m)], las = 2, cex.names = 0.7, cex.axis = 0.8,
            ylab = "False positives", main = size_lab(s), cex.main = 0.85, font.main = 1)
  }
  legend_row(sel_m, fill = fill_m[seq_along(sel_m)])
}

# supplementary figure: squared estimation error over replications (AR(1), kappa = 0.8)
figS1 <- function() {
  par(mfrow = c(1, 2), mar = c(6.2, 4, 1.6, 0.6), mgp = c(2.3, 0.6, 0), font.main = 1)
  for (s in sizes) {
    d <- raw[raw$size == s & raw$scen == "het" & raw$cor == "AR" & raw$kappa == 0.8, ]
    lim <- range(d$MSE)
    boxplot(MSE ~ method, data = d, log = "y", yaxt = "n", xlab = "", ylab = "Squared error", las = 2,
            cex.axis = 0.75, outcex = 0.4, col = "gray90", main = size_lab(s), cex.main = 0.85)
    log_axis(2, lim)
  }
}

# save every figure as PDF (for LaTeX) and PNG at 300 dpi (for Word)
save_fig <- function(name, fun, w, h) {
  pdf(file.path(out_dir, paste0(name, ".pdf")), width = w, height = h); fun(); dev.off()
  png(file.path(out_dir, paste0(name, ".png")), width = w, height = h, units = "in", res = 300); fun(); dev.off()
}
save_fig("fig1_mse_kappa", fig1, 7, 3.6)
save_fig("fig3_mse_misspec", fig2, 7, 3.4)
save_fig("fig2_false_pos", fig3, 7, 3.4)
save_fig("figS1_box_mse", figS1, 7, 3.2)

# console summary
cat("Saved in", normalizePath(out_dir), "\n")
print(list.files(out_dir))
cat("\nMSE ratio to WLS-ALASSO (AR, kappa = 0.8):\n")
for (s in sizes) {
  d <- summ[summ$size == s & summ$scen == "het" & summ$cor == "AR" & summ$kappa == 0.8, ]
  print(round(setNames(d$MSE / d$MSE[d$method == "WLS-ALASSO"], d$method), 2))
}
