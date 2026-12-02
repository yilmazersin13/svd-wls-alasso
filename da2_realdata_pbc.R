# Real data example: primary biliary cirrhosis, repeated laboratory measurements (pbcseq, R package survival)
# Response: log(bilirubin); random intercept and random slope on time (q = 2)
# Baseline covariates (treatment, age, sex) and the fixed time effect are removed by the projection (Remark 1),
# so the candidate covariates are the time-varying laboratory and clinical measurements and their pairwise interactions

# libraries
library(glmnet)
library(lmmlasso)
library(splmm)
library(survival)   # pbcseq data

# functions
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

# competitor: lmmlasso on the original data; x = [Z, X] with the Z columns unpenalized
fit_lmmlasso_rd <- function(y, X, Z, grp, n_grid) {
  N <- length(y); p <- ncol(X); q <- ncol(Z); ebic <- as.numeric(p >= N)
  lmax <- max(abs(crossprod(scale(X), y - mean(y)))) / var(y)
  lams <- lmax * exp(seq(0, log(0.01), length.out = n_grid))
  best <- Inf; b <- rep(0, p); worse <- 0
  for (lam in lams) {
    out <- capture.output(fit <- tryCatch(lmmlasso(x = cbind(Z, X), y = y, z = Z, grp = grp, lambda = lam,
                                                   pdMat = "pdSym", nonpen = 1:q), error = function(e) NULL))
    if (is.null(fit) || !is.finite(fit$bic)) next
    bb <- fit$coefficients[-(1:q)]
    crit <- fit$bic + ebic * 2 * sum(bb != 0) * log(p)
    if (crit < best) { best <- crit; b <- bb; worse <- 0 } else worse <- worse + 1
    if (worse >= 2) break   # path stopped after the criterion increased twice in a row
  }
  if (!is.finite(best)) stop("lmmlasso failed for all lambda values")
  b
}

# competitor: splmm on the original data; lambda1 by BIC or EBIC, lambda2 fixed, random intercept not penalized
fit_splmm_rd <- function(y, X, Z, grp, n_grid, lam2 = 0.1) {
  N <- length(y); p <- ncol(X); q <- ncol(Z); ebic <- p >= N
  lmax <- max(abs(crossprod(scale(X), y - mean(y)))) / var(y)
  # Important: splmm multiplies lam1 by the number of subjects, so the grid is divided by it
  lams <- lmax * exp(seq(0, log(0.01), length.out = n_grid)) / nlevels(factor(grp))
  best <- Inf; b <- rep(0, p); worse <- 0
  for (lam in lams) {
    out <- capture.output(fit <- tryCatch(suppressMessages(splmm(x = cbind(Z, X), y = y, z = Z, grp = grp, lam1 = lam, lam2 = lam2,
                                                nonpen.b = 1:q, nonpen.L = 1, penalty.b = "lasso", penalty.L = "lasso")),
                                          error = function(e) NULL))
    if (is.null(fit)) next
    crit <- if (ebic) fit$ebic else fit$bic
    if (!is.finite(crit)) next
    if (crit < best) { best <- crit; b <- fit$coefficients[-(1:q)]; worse <- 0 } else worse <- worse + 1
    if (worse >= 2) break   # path stopped after the criterion increased twice in a row
  }
  if (!is.finite(best)) stop("splmm failed for all lambda values")
  b
}

# cluster bootstrap: patients are resampled with replacement, selection frequency of each covariate
boot_select <- function(y_list, X_list, Z_list, B, gamma, seed) {
  set.seed(seed)
  n <- length(y_list); p <- ncol(X_list[[1]])
  sel_w <- sel_s <- matrix(NA, B, p)
  for (bb in 1:B) {
    idx <- sample(1:n, n, replace = TRUE)
    tr <- svd_transform(y_list[idx], X_list[idx], Z_list[idx])
    fit <- tryCatch(wls_alasso(tr$X, tr$y, tr$grp, gamma = gamma), error = function(e) NULL)
    if (!is.null(fit)) sel_w[bb, ] <- fit$beta != 0
    bs <- tryCatch(svd_alasso(tr$X, tr$y), error = function(e) NULL)
    if (!is.null(bs)) sel_s[bb, ] <- bs != 0
  }
  cat("bootstrap: requested", B, "failed (WLS, SVD)", sum(is.na(sel_w[, 1])), sum(is.na(sel_s[, 1])), "\n")
  list(wls = colMeans(sel_w, na.rm = TRUE), svd = colMeans(sel_s, na.rm = TRUE))
}

# prediction error on held-out patients, computed on the transformed scale (free of b_i)
pred_error <- function(y_list, X_list, Z_list, b) {
  tr <- svd_transform(y_list, X_list, Z_list)
  e2 <- drop(tr$y - tr$X %*% b)^2
  c(MSPE = mean(e2), MedPE = median(tapply(e2, tr$grp, mean)))
}

# patient-level K-fold cross-validation for all methods
cv_methods <- function(y_list, X_list, Z_list, K, gamma, seed, competitors, n_grid) {
  set.seed(seed)
  n <- length(y_list)
  fold <- sample(rep(1:K, length.out = n))
  out <- list()
  for (k in 1:K) {
    tr_id <- which(fold != k); te_id <- which(fold == k)
    tr <- svd_transform(y_list[tr_id], X_list[tr_id], Z_list[tr_id])
    fits <- list("WLS-ALASSO" = wls_alasso(tr$X, tr$y, tr$grp, gamma = gamma)$beta,
                 "SVD-ALASSO" = svd_alasso(tr$X, tr$y))
    if (competitors) {
      yy <- unlist(y_list[tr_id]); XX <- do.call(rbind, X_list[tr_id]); ZZ <- do.call(rbind, Z_list[tr_id])
      gg <- factor(rep(seq_along(tr_id), sapply(y_list[tr_id], length)))
      fits[["lmmlasso"]] <- tryCatch(fit_lmmlasso_rd(yy, XX, ZZ, gg, n_grid), error = function(e) rep(NA, ncol(XX)))
      fits[["splmm"]] <- tryCatch(fit_splmm_rd(yy, XX, ZZ, gg, n_grid), error = function(e) rep(NA, ncol(XX)))
    }
    for (mname in names(fits)) {
      b <- fits[[mname]]
      pe <- if (anyNA(b)) c(MSPE = NA, MedPE = NA) else pred_error(y_list[te_id], X_list[te_id], Z_list[te_id], b)
      out[[length(out) + 1]] <- data.frame(fold = k, method = mname, MSPE = pe[["MSPE"]], MedPE = pe[["MedPE"]],
                                           size = if (anyNA(b)) NA else sum(b != 0))
    }
    cat("CV fold", k, "of", K, "done\n")
  }
  do.call(rbind, out)
}

# parameters
out_dir <- "pbc_output"
gamma <- 0.01
B <- 100                         # bootstrap replications for the selection frequencies
K <- 5                           # folds for the patient-level cross-validation
seed <- 2026
run_competitors <- TRUE          # lmmlasso and splmm on the full data
run_competitors_cv <- TRUE       # lmmlasso and splmm inside the cross-validation (about 1 hour)
n_grid <- 8
dir.create(out_dir, showWarnings = FALSE)

# load data
d <- survival::pbcseq
d$time <- d$day / 365.25
d$log_bili <- log(d$bili)
d$log_alk <- log(d$alk.phos)
d$log_ast <- log(d$ast)
d$log_platelet <- log(d$platelet)
d$log_protime <- log(d$protime)
main_vars <- c("albumin", "log_alk", "log_ast", "log_platelet", "log_protime", "ascites", "hepato", "spiders", "edema")
need <- c("id", "time", "log_bili", main_vars)
cat("rows:", nrow(d), "| patients:", length(unique(d$id)), "\n")
cat("missing values per variable:\n"); print(colSums(is.na(d[, need])))
d <- d[complete.cases(d[, need]), need]       # Important: rows with missing values are removed
d <- d[order(d$id, d$time), ]
cat("complete rows:", nrow(d), "| patients:", length(unique(d$id)), "\n")

# design: main effects standardized BEFORE the products (avoids main effect / interaction collinearity),
# then all pairwise interactions, then all columns standardized
d[main_vars] <- scale(d[main_vars])
form <- as.formula(paste("~ (", paste(main_vars, collapse = " + "), ")^2 - 1"))
X <- scale(model.matrix(form, data = d))
colnames(X) <- gsub(":", " x ", colnames(X))
cat("max |correlation| between a main effect and an interaction:", round(max(abs(cor(X)[1:9, -(1:9)])), 3), "\n")
y <- d$log_bili
grp <- factor(d$id)
y_list <- split(y, grp)
X_list <- lapply(split(seq_along(y), grp), function(ix) X[ix, , drop = FALSE])
Z_list <- lapply(split(d$time, grp), function(tt) cbind(1, tt))
tr <- svd_transform(y_list, X_list, Z_list)
m_i <- sapply(y_list, length)
cat("patients with m_i <= 2 (no transformed observation):", sum(m_i <= 2), "of", length(m_i), "\n")
# Important: covariates that are constant (or linear in time) within every patient become zero columns
keep <- which(colSums(tr$X^2) > 1e-8)
cat("covariates:", ncol(X), "| removed by the projection:", ncol(X) - length(keep), "| N tilde:", nrow(tr$X), "\n")
X <- X[, keep, drop = FALSE]; tr$X <- tr$X[, keep, drop = FALSE]
X_list <- lapply(X_list, function(M) M[, keep, drop = FALSE])
vars <- colnames(X)

# run the methods on the full data
timer <- function(expr) { t0 <- proc.time()[3]; b <- expr; list(b = b, time = unname(proc.time()[3] - t0)) }
res <- list()
res[["WLS-ALASSO"]] <- timer({ fit_w <- wls_alasso(tr$X, tr$y, tr$grp, gamma = gamma); fit_w$beta })
res[["SVD-ALASSO"]] <- timer(svd_alasso(tr$X, tr$y))
if (run_competitors) {
  Zf <- cbind(1, d$time)
  res[["lmmlasso"]] <- timer(tryCatch(fit_lmmlasso_rd(y, X, Zf, grp, n_grid), error = function(e) rep(NA, ncol(X))))
  res[["splmm"]] <- timer(tryCatch(fit_splmm_rd(y, X, Zf, grp, n_grid), error = function(e) rep(NA, ncol(X))))
}
cat("WLS-ALASSO iterations:", fit_w$iter, "| converged:", fit_w$converged, "\n")

# bootstrap selection frequencies and cross-validation
freq <- boot_select(y_list, X_list, Z_list, B, gamma, seed)
cv <- cv_methods(y_list, X_list, Z_list, K, gamma, seed, run_competitors_cv, n_grid)

# summaries
s2 <- tapply(1 / fit_w$phi - gamma, tr$grp, mean)
pv <- data.frame(patient = names(y_list)[as.integer(names(s2))], m_i = m_i[as.integer(names(s2))], sigma2 = as.numeric(s2))
cvm <- aggregate(cbind(MSPE, MedPE, size) ~ method, data = cv, FUN = mean)
summ <- data.frame(method = names(res),
                   selected = sapply(res, function(r) if (anyNA(r$b)) NA else sum(r$b != 0)),
                   time = sapply(res, function(r) r$time))
summ <- merge(summ, cvm, by = "method", all.x = TRUE)
cat("\nMethods (full-data selection, time in seconds, mean CV prediction errors):\n"); print(summ, row.names = FALSE, digits = 3)
cat("\nPatient-level residual variances (WLS-ALASSO):\n"); print(summary(pv$sigma2))
cat("ratio of the 90% and 10% quantiles:", round(quantile(pv$sigma2, 0.9) / quantile(pv$sigma2, 0.1), 1), "\n")
show <- which(rowSums(as.matrix(sapply(res, function(r) r$b != 0)), na.rm = TRUE) > 0)
cat("\nCovariates selected by at least one method:\n")
if (length(show) > 0) {
  est <- matrix(sapply(res, function(r) r$b[show]), nrow = length(show), dimnames = list(vars[show], names(res)))
  print(round(cbind(est, freq_WLS = freq$wls[show], freq_SVD = freq$svd[show]), 3))
}

# outputs for the paper tables and figures (da2_pbc_figures.R)
write.csv(data.frame(covariate = vars, sapply(res, function(r) r$b), freq_wls = freq$wls, freq_svd = freq$svd),
          file.path(out_dir, "pbc_all_coefficients.csv"), row.names = FALSE)
write.csv(summ, file.path(out_dir, "pbc_methods.csv"), row.names = FALSE)
write.csv(cv, file.path(out_dir, "pbc_cv.csv"), row.names = FALSE)
write.csv(pv, file.path(out_dir, "pbc_patient_var.csv"), row.names = FALSE)
writeLines(c(sprintf("visits=%d", nrow(d)), sprintf("patients=%d", length(m_i)), sprintf("patients_m_le_2=%d", sum(m_i <= 2)),
             sprintf("N_tilde=%d", nrow(tr$X)), sprintf("p=%d", ncol(X)), sprintf("B=%d", B), sprintf("K=%d", K)),
           file.path(out_dir, "pbc_info.txt"))
cat("\nSaved in", normalizePath(out_dir), "\n"); print(list.files(out_dir))
