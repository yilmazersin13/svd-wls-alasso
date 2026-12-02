# Simulation study for SVD random-effects elimination + WLS-ALASSO (Aydin and Yilmaz)
# Design adapted from Li et al. (2018), Examples 5.1 to 5.4: random intercept and random slope on time
# Outputs (in out_dir): sim_results_raw.csv, sim_summary.csv, LaTeX tables, PDF figures

# libraries
library(glmnet)     # lasso solver used inside the WLS-ALASSO steps
library(MASS)       # mvrnorm
library(lmmlasso)   # competitor, Schelldorfer et al. (2011); CRAN archive version 0.1-2
library(splmm)      # competitor, penalizes fixed and random effects (p >> n)
library(parallel)

# functions

# covariance of the candidate covariates
make_sigma_x <- function(p, rho, cor_type) {
  if (cor_type == "AR") return(rho^abs(outer(1:p, 1:p, "-")))
  S <- matrix(rho, p, p); diag(S) <- 1; S
}

# one longitudinal data set
# y_ij = 1 + t_j + x_ij' beta + b_i0 + b_i1 t_j + e_ij, x_ij = u_i + e_ij (30% of the variance between subjects)
gen_data <- function(n, m, p, rho, cor_type, kappa, scen, beta, Sigma_b) {
  Sx <- make_sigma_x(p, rho, cor_type)
  tt <- (0:(m - 1)) / (m - 1)
  Z <- cbind(1, tt)
  y_list <- X_list <- Z_list <- sig_list <- vector("list", n)
  for (i in 1:n) {
    u <- mvrnorm(1, rep(0, p), 0.3 * Sx)
    X <- matrix(u, m, p, byrow = TRUE) + mvrnorm(m, rep(0, p), 0.7 * Sx)
    if (scen == "nonnormal") {
      b <- drop(t(chol(Sigma_b)) %*% ((rchisq(2, 1) - 1) / sqrt(2)))
    } else {
      b <- mvrnorm(1, c(0, 0), Sigma_b)
    }
    # Important: b_i0 depends on the subject means of x1 (active) and x20 (inactive)
    if (scen == "bxcorr") b[1] <- b[1] + 0.8 * (u[1] + u[20]) / sqrt(2 * 0.3)
    if (scen == "within") {
      sig <- exp(kappa * (2 * tt - 1))
    } else {
      sig <- rep(exp(kappa * rnorm(1)), m)
    }
    e <- if (scen == "nonnormal") sig * rt(m, 3) / sqrt(3) else sig * rnorm(m)
    y_list[[i]] <- drop(1 + tt + X %*% beta + Z %*% b + e)
    X_list[[i]] <- X; Z_list[[i]] <- Z; sig_list[[i]] <- sig
  }
  list(y = y_list, X = X_list, Z = Z_list, sig = sig_list)
}

# SVD transform (Section 2): U_i2' Z_i = 0, Ytil_i = U_i2' Y_i, Xtil_i = U_i2' X_i
svd_transform <- function(y_list, X_list, Z_list) {
  yt <- Xt <- grp <- U2 <- list()
  for (i in seq_along(y_list)) {
    Zi <- Z_list[[i]]; mi <- nrow(Zi); q <- ncol(Zi)
    if (mi <= q) next   # subject gives no transformed observation
    U <- svd(Zi, nu = mi)$u
    U2[[i]] <- U[, (q + 1):mi, drop = FALSE]
    yt[[i]] <- drop(t(U2[[i]]) %*% y_list[[i]])
    Xt[[i]] <- t(U2[[i]]) %*% X_list[[i]]
    grp[[i]] <- rep(i, mi - q)
  }
  list(y = unlist(yt), X = do.call(rbind, Xt), grp = unlist(grp), U2 = U2)
}

# BIC (p < N tilde) or EBIC with gamma = 1 (p >= N tilde, Chen and Chen 2008) on the weighted RSS
info_crit <- function(wrss, df, n_eff, p, ebic) {
  n_eff * log(wrss / n_eff) + df * log(n_eff) + ebic * 2 * df * log(p)
}

# Weighted adaptive lasso, eq. (3.2):
# argmin (y - X b)' Phi (y - X b) + lambda * sum_k w_k |b_k|
# solved as a plain lasso on Xs = Phi^(1/2) X diag(1/w), ys = Phi^(1/2) y, then b = gamma / w
# w_k = Inf means the covariate is excluded; lambda is chosen by info_crit on the glmnet path
wlasso <- function(X, y, phi, w, ebic) {
  n_eff <- nrow(X); p <- ncol(X)
  b <- rep(0, p)
  keep <- which(is.finite(w))
  if (length(keep) == 0) return(b)
  sw <- sqrt(phi)
  Xs <- sweep(sw * X[, keep, drop = FALSE], 2, w[keep], "/")
  ys <- sw * y
  if (length(keep) == 1) {
    b[keep] <- sum(X[, keep] * phi * y) / sum(X[, keep]^2 * phi)
    return(b)
  }
  fit <- glmnet(Xs, ys, standardize = FALSE, intercept = FALSE, nlambda = 60,
                dfmax = min(length(keep), floor(n_eff / 2)))
  B <- as.matrix(fit$beta) / w[keep]
  best <- Inf
  for (l in seq_len(ncol(B))) {
    df <- sum(B[, l] != 0)
    if (df >= n_eff / 2) next
    wrss <- sum(phi * (y - X[, keep, drop = FALSE] %*% B[, l])^2)
    crit <- info_crit(wrss, df, n_eff, p, ebic)
    if (crit < best) { best <- crit; b[] <- 0; b[keep] <- B[, l] }
  }
  b
}

# pilot estimator (Step 1(i)): OLS if p < N tilde, lasso otherwise
pilot_fit <- function(X, y, ebic) {
  if (ncol(X) < nrow(X)) return(drop(qr.coef(qr(X), y)))
  wlasso(X, y, rep(1, nrow(X)), rep(1, ncol(X)), ebic)
}

# subject-level weights (Steps 1(ii) and 3): phi_ij = 1 / (mean_j res_ij^2 + gamma)
subject_weights <- function(res, grp, gamma) {
  s2 <- tapply(drop(res)^2, grp, mean)
  as.numeric(1 / (s2[as.character(grp)] + gamma))
}

# WLS-ALASSO, Algorithm 1 Stage 1
wls_alasso <- function(X, y, grp, gamma = 0.01, nu = 2, tol = 1e-4, maxit = 20) {
  n_eff <- nrow(X); p <- ncol(X); high <- p >= n_eff
  ebic <- as.numeric(high)
  b_pilot <- pilot_fit(X, y, ebic)
  phi <- subject_weights(y - X %*% b_pilot, grp, gamma)
  if (!high) {
    b0 <- drop(lm.wfit(X, y, phi)$coefficients)
  } else {
    b0 <- wlasso(X, y, phi, rep(1, p), ebic)
  }
  w <- abs(b0)^(-nu)
  b <- b0; conv <- FALSE
  for (it in 1:maxit) {
    b_new <- wlasso(X, y, phi, w, ebic)
    phi <- subject_weights(y - X %*% b_new, grp, gamma)
    if (sqrt(sum((b_new - b)^2)) < tol) { b <- b_new; conv <- TRUE; break }
    b <- b_new
  }
  list(beta = b, phi = phi, iter = it, converged = conv)
}

# SVD + ALASSO without observation weights
svd_alasso <- function(X, y, nu = 2) {
  ebic <- as.numeric(ncol(X) >= nrow(X))
  b0 <- pilot_fit(X, y, ebic)
  wlasso(X, y, rep(1, nrow(X)), abs(b0)^(-nu), ebic)
}

# oracle: GLS on the transformed data, true support, true Var(e_i tilde) = U2' diag(sig_i^2) U2
oracle_transformed <- function(tr, dat, A) {
  p <- ncol(tr$X); XtX <- 0; Xty <- 0
  for (i in seq_along(tr$U2)) {
    if (is.null(tr$U2[[i]])) next
    idx <- which(tr$grp == i)
    Ci <- t(tr$U2[[i]]) %*% diag(dat$sig[[i]]^2, length(dat$sig[[i]])) %*% tr$U2[[i]]
    Ci_inv <- solve(Ci)
    XA <- tr$X[idx, A, drop = FALSE]
    XtX <- XtX + t(XA) %*% Ci_inv %*% XA
    Xty <- Xty + t(XA) %*% Ci_inv %*% tr$y[idx]
  }
  b <- rep(0, p); b[A] <- solve(XtX, Xty); b
}

# competitor: lmmlasso, lambda chosen by BIC (p < N) or EBIC (p >= N) over a grid
fit_lmmlasso <- function(dat, n_grid) {
  y <- unlist(dat$y); X <- do.call(rbind, dat$X); Z <- do.call(rbind, dat$Z)
  grp <- factor(rep(seq_along(dat$y), sapply(dat$y, length)))
  N <- length(y); p <- ncol(X); ebic <- as.numeric(p >= N)
  Xs <- scale(X); yr <- y - mean(y)
  lmax <- max(abs(crossprod(Xs, yr))) / var(y)
  lams <- lmax * exp(seq(0, log(0.01), length.out = n_grid))
  best <- Inf; b <- rep(0, p); worse <- 0
  for (lam in lams) {
    out <- capture.output(fit <- tryCatch(lmmlasso(x = cbind(1, Z[, 2], X), y = y, z = Z, grp = grp, lambda = lam,
                                                   pdMat = "pdSym", nonpen = 1:2), error = function(e) NULL))
    if (is.null(fit) || !is.finite(fit$bic)) next
    bb <- fit$coefficients[-(1:2)]
    crit <- fit$bic + ebic * 2 * sum(bb != 0) * log(p)
    if (crit < best) { best <- crit; b <- bb; worse <- 0 } else worse <- worse + 1
    if (worse >= 2) break   # path stopped after the criterion increased twice in a row
  }
  if (!is.finite(best)) stop("lmmlasso failed for all lambda values")
  b
}

# competitor: splmm, lambda1 chosen by BIC or EBIC over a grid, lambda2 fixed (random intercept not penalized)
fit_splmm <- function(dat, n_grid, lam2 = 0.1) {
  y <- unlist(dat$y); X <- do.call(rbind, dat$X); Z <- do.call(rbind, dat$Z)
  grp <- factor(rep(seq_along(dat$y), sapply(dat$y, length)))
  N <- length(y); p <- ncol(X); ebic <- p >= N
  Xs <- scale(X); yr <- y - mean(y)
  lmax <- max(abs(crossprod(Xs, yr))) / var(y)
  # Important: splmm multiplies lam1 by the number of subjects, so the grid is divided by it
  lams <- lmax * exp(seq(0, log(0.01), length.out = n_grid)) / nlevels(grp)
  best <- Inf; b <- rep(0, p); worse <- 0
  for (lam in lams) {
    out <- capture.output(fit <- tryCatch(suppressMessages(splmm(x = cbind(1, Z[, 2], X), y = y, z = Z, grp = grp, lam1 = lam, lam2 = lam2,
                                                nonpen.b = 1:2, nonpen.L = 1, penalty.b = "lasso", penalty.L = "lasso")),
                                          error = function(e) NULL))
    if (is.null(fit)) next
    crit <- if (ebic) fit$ebic else fit$bic
    if (!is.finite(crit)) next
    if (crit < best) { best <- crit; b <- fit$coefficients[-(1:2)]; worse <- 0 } else worse <- worse + 1
    if (worse >= 2) break   # path stopped after the criterion increased twice in a row
  }
  if (!is.finite(best)) stop("splmm failed for all lambda values")
  b
}

# 95% coverage for WLS-ALASSO: WLS refit on the selected set, cluster-robust sandwich
# V = (X_S' Phi X_S)^-1 [sum_i X_iS' Phi_i r_i r_i' Phi_i X_iS] (X_S' Phi X_S)^-1
coverage_wlsa <- function(tr, fit, beta) {
  S <- which(fit$beta != 0); A <- which(beta != 0)
  cover <- rep(NA, length(A))
  if (length(S) == 0 || length(S) >= nrow(tr$X)) return(cover)
  XS <- tr$X[, S, drop = FALSE]; phi <- fit$phi
  bS <- drop(lm.wfit(XS, tr$y, phi)$coefficients)
  r <- tr$y - XS %*% bS
  bread <- solve(crossprod(XS * phi, XS))
  meat <- 0
  for (g in unique(tr$grp)) {
    idx <- which(tr$grp == g)
    s <- crossprod(XS[idx, , drop = FALSE] * phi[idx], r[idx])
    meat <- meat + s %*% t(s)
  }
  se <- sqrt(diag(bread %*% meat %*% bread))
  for (k in seq_along(A)) {
    j <- match(A[k], S)
    if (!is.na(j)) cover[k] <- abs(bS[j] - beta[A[k]]) <= 1.96 * se[j]
  }
  cover
}

# metrics: MSE over the candidate covariates, sensitivity, specificity, model size
get_metrics <- function(bhat, beta) {
  A <- beta != 0
  sel <- bhat != 0
  c(MSE = sum((bhat - beta)^2), TPR = mean(sel[A]), Spec = mean(!sel[!A]), Size = sum(sel))
}

# one replication of one cell; every method is fitted on the same data set
one_rep <- function(r, cell, pars) {
  set.seed(pars$seed + 10000 * cell$id + r)
  dat <- gen_data(cell$n, cell$m, cell$p, cell$rho, cell$cor, cell$kappa, cell$scen, pars$beta(cell$p), pars$Sigma_b)
  beta <- pars$beta(cell$p); A <- which(beta != 0)
  tr <- svd_transform(dat$y, dat$X, dat$Z)
  rows <- list(); cover <- rep(NA, length(A))
  run <- function(name, expr) {
    t0 <- proc.time()[3]
    b <- tryCatch(expr, error = function(e) NULL)
    tm <- proc.time()[3] - t0
    if (is.null(b)) {
      rows[[name]] <<- data.frame(method = name, failed = 1, MSE = NA, TPR = NA, Spec = NA, Size = NA, Time = tm)
    } else {
      rows[[name]] <<- data.frame(method = name, failed = 0, t(get_metrics(b, beta)), Time = tm)
    }
    b
  }
  fit_w <- NULL
  run("WLS-ALASSO", { fit_w <- wls_alasso(tr$X, tr$y, tr$grp, gamma = pars$gamma); fit_w$beta })
  if (!is.null(fit_w)) cover <- coverage_wlsa(tr, fit_w, beta)
  run("SVD-ALASSO", svd_alasso(tr$X, tr$y))
  if (pars$run_competitors && r <= pars$R_comp) {
    run("lmmlasso", fit_lmmlasso(dat, pars$n_grid))
    run("splmm", fit_splmm(dat, pars$n_grid))
  }
  run("Oracle-T", oracle_transformed(tr, dat, A))
  out <- do.call(rbind, rows)
  out$rep <- r; out$cell <- cell$id
  out$cover <- ifelse(out$method == "WLS-ALASSO", mean(cover, na.rm = TRUE), NA)
  out
}

# LaTeX table (booktabs style) from a data frame of already formatted columns
write_tex_table <- function(df, file, caption, label) {
  cols <- paste(rep("l", ncol(df)), collapse = "")
  lines <- c("\\begin{table}[ht]", "\\centering", "\\small",
             paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
             paste0("\\begin{tabular}{", cols, "}"), "\\toprule",
             paste(paste(names(df), collapse = " & "), "\\\\"), "\\midrule")
  for (i in 1:nrow(df)) lines <- c(lines, paste(paste(df[i, ], collapse = " & "), "\\\\"))
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file)
}

# parameters
pilot <- FALSE                 # Important: TRUE = timing run (2 cells, 3 replications); set FALSE for the full study
R_full <- 200                # replications for WLS-ALASSO, SVD-ALASSO and the oracle
R_comp_full <- 30            # replications for lmmlasso and splmm (much slower)
R <- if (pilot) 3 else R_full
R_comp <- if (pilot) 3 else R_comp_full
n_cores <- max(1, detectCores() - 1)
out_dir <- "sim_output"
dir.create(out_dir, showWarnings = FALSE)

pars <- list(
  seed = 2026,
  gamma = 0.01,                                          # offset in the weights
  Sigma_b = 0.64 * matrix(c(1, 0.5, 0.5, 1), 2, 2),      # random intercept and slope
  beta = function(p) { b <- rep(0, p); b[c(1, 2, 5, 10)] <- c(3, 1.5, 2, 2); b },   # as in Li et al. (2018)
  run_competitors = TRUE,
  R_comp = R_comp,
  n_grid = 4                                             # lambda grid size for lmmlasso and splmm
)

sizes <- list(D1 = c(n = 200, m = 8, p = 100), D2 = c(n = 100, m = 5, p = 600))
cell_list <- list(); id <- 0
for (s in names(sizes)) {
  for (k in c(0, 0.4, 0.8, 1.2)) cell_list[[length(cell_list) + 1]] <- list(size = s, cor = "AR", kappa = k, scen = "het")
  for (k in c(0, 0.8)) cell_list[[length(cell_list) + 1]] <- list(size = s, cor = "CS", kappa = k, scen = "het")
  for (sc in c("within", "bxcorr", "nonnormal")) cell_list[[length(cell_list) + 1]] <- list(size = s, cor = "AR", kappa = 0.8, scen = sc)
}
for (j in seq_along(cell_list)) {
  cs <- cell_list[[j]]
  cell_list[[j]] <- c(cs, list(id = j, n = sizes[[cs$size]][["n"]], m = sizes[[cs$size]][["m"]],
                               p = sizes[[cs$size]][["p"]], rho = 0.5))
}
cells <- do.call(rbind, lapply(cell_list, function(z) data.frame(cell = z$id, size = z$size, n = z$n, m = z$m, p = z$p,
                                                                cor = z$cor, kappa = z$kappa, scen = z$scen)))
if (pilot) cell_list <- Filter(function(z) z$scen == "het" && z$cor == "AR" && z$kappa == 0.8, cell_list)
print(cells)

# run the simulation
cl <- makeCluster(n_cores)
clusterEvalQ(cl, { library(glmnet); library(MASS); library(lmmlasso); library(splmm) })
clusterExport(cl, c("make_sigma_x", "gen_data", "svd_transform", "info_crit", "wlasso", "pilot_fit",
                    "subject_weights", "wls_alasso", "svd_alasso", "oracle_transformed", "fit_lmmlasso",
                    "fit_splmm", "coverage_wlsa", "get_metrics", "one_rep"))
raw <- list()
for (j in seq_along(cell_list)) {
  t0 <- proc.time()[3]
  res <- parLapply(cl, 1:R, one_rep, cell = cell_list[[j]], pars = pars)
  raw[[j]] <- do.call(rbind, res)
  cat(sprintf("cell %d of %d done (%.1f min)\n", j, length(cell_list), (proc.time()[3] - t0) / 60))
}
stopCluster(cl)
raw <- merge(do.call(rbind, raw), cells, by = "cell")
write.csv(raw, file.path(out_dir, "sim_results_raw.csv"), row.names = FALSE)
if (pilot) {
  slow <- c("lmmlasso", "splmm")
  tm <- tapply(raw$Time, list(raw$size, raw$method %in% slow), mean)
  n_cells <- table(cells$size)
  hours <- sum(n_cells[rownames(tm)] * (R_full * tm[, "FALSE"] * 3 + R_comp_full * tm[, "TRUE"] * 2)) / n_cores / 3600
  cat("\nMean time per method and replication (seconds):\n")
  print(round(tapply(raw$Time, list(raw$method, raw$size), mean), 2))
  cat(sprintf("\nProjected time of the full run on %d cores: about %.1f hours\n", n_cores, hours))
}

# summarize: failed replications are reported and discarded (not replaced)
methods <- c("WLS-ALASSO", "SVD-ALASSO", "lmmlasso", "splmm", "Oracle-T")
methods <- methods[methods %in% raw$method]
summ <- do.call(rbind, lapply(split(raw, list(raw$cell, raw$method), drop = TRUE), function(d) {
  ok <- d[d$failed == 0, ]
  data.frame(cell = d$cell[1], method = d$method[1], requested = nrow(d), failed = sum(d$failed), valid = nrow(ok),
             MSE = mean(ok$MSE), MSE_sd = sd(ok$MSE), TPR = mean(ok$TPR), Spec = mean(ok$Spec),
             Size = mean(ok$Size), Time = mean(ok$Time), Cover = mean(ok$cover, na.rm = TRUE))
}))
summ <- merge(summ, cells, by = "cell")
summ$method <- factor(summ$method, levels = methods)
summ <- summ[order(summ$cell, summ$method), ]
write.csv(summ, file.path(out_dir, "sim_summary.csv"), row.names = FALSE)
cat("\nFailed replications (requested / failed / valid):\n")
print(summ[summ$failed > 0, c("cell", "method", "requested", "failed", "valid")])
cat("\nSummary:\n")
print(summ[, c("cell", "size", "cor", "scen", "kappa", "method", "MSE", "MSE_sd", "TPR", "Spec", "Size", "Time", "Cover")],
      digits = 3, row.names = FALSE)

if (!pilot) {   # tables and figures need all cells
  # tables: one per size and design block; oracles have no selection columns
  scen_label <- function(d) ifelse(d$scen == "het", paste0(d$cor, ", $\\kappa=", d$kappa, "$"),
                            c(within = "within-subject het.", bxcorr = "$b_i$ correlated with $X_i$",
                              nonnormal = "non-normal $b_i$, $t_3$ errors")[d$scen])
  for (s in names(sizes)) {
    for (blk in c("het", "mis")) {
      d <- summ[summ$size == s & (if (blk == "het") summ$scen == "het" else summ$scen != "het"), ]
      is_or <- d$method == "Oracle-T"
      tab <- data.frame(Setting = scen_label(d), Method = as.character(d$method),
                        MSE = sprintf("%.3f (%.3f)", d$MSE, d$MSE_sd),
                        Sens = ifelse(is_or, "", sprintf("%.2f", d$TPR)),
                        Spec = ifelse(is_or, "", sprintf("%.2f", d$Spec)),
                        Size = ifelse(is_or, "", sprintf("%.1f", d$Size)),
                        Time = sprintf("%.2f", d$Time))
      tab$Setting[duplicated(tab$Setting)] <- ""
      sz <- sizes[[s]]
      cap <- sprintf("Simulation results, $n=%d$, $m=%d$, $p=%d$ (%d replications; %d for lmmlasso and splmm). MSE (SD), sensitivity, specificity, model size and time in seconds.",
                     sz[["n"]], sz[["m"]], sz[["p"]], R, R_comp)
      write_tex_table(tab, file.path(out_dir, sprintf("tab_%s_%s.tex", s, blk)), cap, sprintf("tab:%s_%s", s, blk))
    }
  }

  # figure 1: MSE against heteroskedasticity strength (AR design), one panel per size
  pdf(file.path(out_dir, "fig_mse_kappa.pdf"), width = 7, height = 3.4)
  par(mfrow = c(1, 2), mar = c(4, 4, 1.5, 0.5), mgp = c(2.2, 0.7, 0))
  plot_methods <- methods
  pch_m <- seq_along(plot_methods); lty_m <- seq_along(plot_methods)
  for (s in names(sizes)) {
    d <- summ[summ$size == s & summ$scen == "het" & summ$cor == "AR", ]
    yl <- range(d$MSE, na.rm = TRUE)
    plot(NA, xlim = c(0, 1.2), ylim = yl, log = "y", xlab = expression(kappa), ylab = "MSE",
         main = sprintf("n=%d, m=%d, p=%d", sizes[[s]][["n"]], sizes[[s]][["m"]], sizes[[s]][["p"]]), cex.main = 0.9)
    for (k in seq_along(plot_methods)) {
      dd <- d[d$method == plot_methods[k], ]
      dd <- dd[order(dd$kappa), ]
      lines(dd$kappa, dd$MSE, type = "b", pch = pch_m[k], lty = lty_m[k], cex = 0.7)
    }
  }
  legend("topleft", legend = plot_methods, pch = pch_m, lty = lty_m, bty = "n", cex = 0.6)
  dev.off()

  # figure 2: MSE under the misspecification settings (log scale), one panel per size
  pdf(file.path(out_dir, "fig_mse_misspec.pdf"), width = 7, height = 3.4)
  par(mfrow = c(1, 2), mar = c(6, 4, 1.5, 0.5), mgp = c(2.2, 0.7, 0))
  for (s in names(sizes)) {
    d <- summ[summ$size == s & summ$scen != "het", ]
    M <- tapply(d$MSE, list(d$method, d$scen), mean)
    M <- M[, c("within", "bxcorr", "nonnormal"), drop = FALSE]
    barplot(t(M), beside = TRUE, log = "y", las = 2, ylab = "MSE", cex.names = 0.6,
            main = sprintf("n=%d, m=%d, p=%d", sizes[[s]][["n"]], sizes[[s]][["m"]], sizes[[s]][["p"]]), cex.main = 0.9)
  }
  legend("topright", legend = c("within", "b-X corr.", "non-normal"), fill = gray.colors(3), bty = "n", cex = 0.6)
  dev.off()
}

cat("\nSaved in", normalizePath(out_dir), "\n")
print(list.files(out_dir))
