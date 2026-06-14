###############################################################################
## Assignment 2 - Exercise 2: DYNAMIC FACTOR MODELS
## Single self-contained script (Questions 1-6).
##
## Authors: Niccolo Bianchi, Milo Barbavara
##
## How to run:
##   source("ex2.R")  -- runs everything; plots go to R's graphics device,
##                        CSV tables go to ~/ex2_output. No FRED API key needed.
###############################################################################

## ===========================================================================
## 0. SETUP
## ===========================================================================
pkgs <- c("zoo", "xts", "vars", "ggplot2")
to_install <- pkgs[!(pkgs %in% rownames(installed.packages()))]
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(pkgs, require, character.only = TRUE))
HAS_DFMS <- requireNamespace("dfms", quietly = TRUE)   # optional (Q5)
options(timeout = 300)

## --- output folder (CSV tables only; plots are drawn on screen) ---
## Write to a SHORT path in the home/Documents folder. The app's working
## directory is very deeply nested, and a relative "output/" there exceeds the
## Windows ~260-character path limit, so file writes silently fail. Using the
## home directory keeps paths short. Change OUT_DIR if you prefer another folder.
OUT_DIR <- file.path(path.expand("~"), "ex2_output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
ok_write <- function(d) {
  tf <- file.path(d, ".w"); r <- tryCatch({ file.create(tf); file.exists(tf) },
                                          error = function(e) FALSE)
  if (isTRUE(r)) unlink(tf); isTRUE(r)
}
if (!dir.exists(OUT_DIR) || !ok_write(OUT_DIR)) {
  OUT_DIR <- file.path(tempdir(), "ex2_output"); dir.create(OUT_DIR, showWarnings = FALSE)
}
OUT_DIR <- normalizePath(OUT_DIR, winslash = "/", mustWork = FALSE)
## safe CSV writer: re-creates the folder if it has gone missing
write_out <- function(df, name) {
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  write.csv(df, file.path(OUT_DIR, name), row.names = FALSE)
}
message("Output folder (CSV tables only): ", OUT_DIR)
if (interactive()) par(ask = TRUE)   # page through plots one at a time

## --- sample window --------------------------------------------------------
## The COVID-19 spike of 2020 is a huge common outlier: it inflates the factor
## variance (pushing Bai-Ng toward more factors) and blows up the out-of-sample
## RMSE. Set EXCLUDE_COVID <- TRUE (recommended) to end the sample in 2019-12.
EXCLUDE_COVID <- TRUE
SAMPLE_START  <- as.Date("1960-01-01")
SAMPLE_END    <- if (EXCLUDE_COVID) as.Date("2019-12-31") else as.Date("2024-12-31")

## --- the macro panel (>12 monthly series) ---------------------------------
## Stock-Watson transformation codes (tcode):
##   1=level  2=first diff  4=log  5=100*dlog (growth)  6=100*d^2 log
panel <- data.frame(
  id = c(
    "INDPRO","RPI","CUMFNS","DPCERA3M086SBEA",                 # real activity
    "PAYEMS","MANEMP","UNRATE","AWHMAN",                       # employment
    "CPIAUCSL","CPILFESL","PCEPI","PPIACO","WTISPLC",          # prices
    "HOUST","PERMIT",                                          # housing
    "M1SL","M2SL","FEDFUNDS","GS10","TB3MS","BAA","AAA","REALLN", # money/financial
    "UMCSENT"                                                  # expectations
  ),
  label = c(
    "Industrial production","Real personal income","Capacity util. mfg.","Real PCE",
    "Nonfarm payrolls","Manufacturing employment","Unemployment rate","Avg weekly hours mfg.",
    "CPI all items","CPI core","PCE price index","PPI all commodities","WTI oil price",
    "Housing starts","Building permits",
    "M1 money stock","M2 money stock","Fed funds rate","10y Treasury","3m T-bill",
    "Baa corporate yield","Aaa corporate yield","Real estate loans",
    "Consumer sentiment"
  ),
  category = c(
    rep("Real activity",4), rep("Employment",4), rep("Prices",5),
    rep("Housing",2), rep("Money/Financial",8), "Expectations"
  ),
  tcode = c(5,5,1,5, 5,5,2,1, 6,6,6,6,6, 4,4, 6,6,2,2,2,2,2,6, 2),
  stringsAsFactors = FALSE
)
TARGET_ID <- "INDPRO"

## --- helpers --------------------------------------------------------------
## Robust direct download of a FRED series CSV (no API key, no quantmod).
fred_csv <- function(id, tries = 4) {
  url <- paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?id=", id)
  tmp <- tempfile(fileext = ".csv")
  methods <- c("libcurl", "wininet", "curl", "auto")
  for (attempt in 1:tries) {
    for (m in methods) {
      ok <- tryCatch({
        suppressWarnings(utils::download.file(url, tmp, method = m,
                                              quiet = TRUE, mode = "wb"))
        file.exists(tmp) && file.info(tmp)$size > 50
      }, error = function(e) FALSE)
      if (isTRUE(ok)) {
        d  <- utils::read.csv(tmp, stringsAsFactors = FALSE, na.strings = c("", "."))
        dt <- as.Date(d[[1]]); val <- suppressWarnings(as.numeric(d[[2]]))
        x  <- xts(val, order.by = dt); colnames(x) <- id
        return(x)
      }
    }
    Sys.sleep(2)
  }
  stop("Could not download '", id, "' from FRED after ", tries, " attempts.")
}
fred_monthly <- function(id, start = SAMPLE_START, end = SAMPLE_END) {
  x <- fred_csv(id); x <- x[paste0(start, "/", end)]
  ep <- endpoints(x, on = "months")
  xm <- period.apply(x, INDEX = ep, FUN = function(v) mean(v, na.rm = TRUE))
  index(xm) <- as.Date(as.yearmon(index(xm))); colnames(xm) <- id; xm
}
transform_series <- function(x, tcode) {
  x <- as.numeric(x)
  switch(as.character(tcode),
    "1" = x, "2" = c(NA, diff(x)), "4" = log(x),
    "5" = c(NA, 100 * diff(log(x))),
    "6" = c(NA, NA, 100 * diff(diff(log(x)))),
    stop("Unknown tcode: ", tcode))
}
standardize <- function(X) {
  mu <- colMeans(X, na.rm = TRUE); sg <- apply(X, 2, sd, na.rm = TRUE)
  list(Z = sweep(sweep(X, 2, mu, "-"), 2, sg, "/"), mean = mu, sd = sg)
}
mae  <- function(e) mean(abs(e),  na.rm = TRUE)
rmse <- function(e) sqrt(mean(e^2, na.rm = TRUE))

message("Setup complete: ", nrow(panel), " series; dfms available = ", HAS_DFMS,
        "; EXCLUDE_COVID = ", EXCLUDE_COVID)


## ===========================================================================
## QUESTION 1 - Data construction and transformations
## ===========================================================================
message("\n[Q1] Downloading and transforming the panel ...")
raw <- do.call(merge, lapply(panel$id, fred_monthly))
colnames(raw) <- panel$id

X_trans <- raw
for (j in seq_len(ncol(raw))) X_trans[, j] <- transform_series(raw[, j], panel$tcode[j])

first_full <- which(complete.cases(X_trans))[1]
if (is.na(first_full)) {
  cov <- rowMeans(!is.na(X_trans)); first_full <- which(cov >= 0.90)[1]
}
X_trans <- X_trans[first_full:nrow(X_trans), ]

X_mat <- as.matrix(X_trans)
for (j in seq_len(ncol(X_mat))) {
  v <- X_mat[, j]
  if (any(is.na(v))) {
    v <- na.approx(v, na.rm = FALSE)
    v <- na.locf(v, na.rm = FALSE); v <- na.locf(v, fromLast = TRUE, na.rm = FALSE)
    X_mat[, j] <- v
  }
}
dates <- index(X_trans)
std <- standardize(X_mat)
Z <- std$Z; rownames(Z) <- as.character(dates); colnames(Z) <- panel$id
Tn <- nrow(Z); N <- ncol(Z)

cat("Start:", as.character(min(dates)), " End:", as.character(max(dates)),
    " T:", Tn, " N:", N, "\n")

plot(xts(Z[, "INDPRO"], order.by = dates),
     main = "Industrial production (transformed & standardized)")


## ===========================================================================
## QUESTION 2 - Static factor estimation by principal components
## ===========================================================================
message("\n[Q2] PCA factor extraction ...")
S   <- crossprod(Z) / Tn
eig <- eigen(S, symmetric = TRUE)
vals <- eig$values; vecs <- eig$vectors
Fhat_all <- Z %*% vecs
colnames(Fhat_all) <- paste0("F", seq_len(N))

var_share <- vals / sum(vals); cum_share <- cumsum(var_share)
rmax <- 12          # raised so Bai-Ng can find an interior minimum (Q3)
n_scree <- 8        # bars shown in the scree plot
cat("\n==== Variance explained ====\n")
print(data.frame(component = 1:n_scree, eigenvalue = round(vals[1:n_scree], 3),
                 share = round(var_share[1:n_scree], 3),
                 cumulative = round(cum_share[1:n_scree], 3)))

barplot(var_share[1:n_scree], names.arg = 1:n_scree, xlab = "Component",
        ylab = "Share of variance", main = "Scree plot")

r_show <- 3
load_mat <- vecs[, 1:r_show, drop = FALSE]
for (j in 1:r_show) load_mat[, j] <- load_mat[, j] * sqrt(vals[j])
rownames(load_mat) <- panel$id; colnames(load_mat) <- paste0("F", 1:r_show)
cat("\n==== Loadings on first 3 factors (sorted by |F1|) ====\n")
print(round(load_mat[order(abs(load_mat[, 1]), decreasing = TRUE), ], 3))
write_out(data.frame(series = panel$id, label = panel$label,
                     category = panel$category, round(load_mat, 3)),
          "02_loadings.csv")

plot.zoo(xts(Fhat_all[, 1:r_show], order.by = dates),
         main = "Estimated PCA factors (F1-F3)", xlab = "")

cors <- apply(Z, 2, function(z) cor(z, Fhat_all[, 1]))
cat("\n==== Mean |corr with F1| by category ====\n")
print(round(sort(tapply(abs(cors), panel$category, mean), decreasing = TRUE), 3))


## ===========================================================================
## QUESTION 3 - Choosing the number of factors (Bai & Ng, 2002)
## ===========================================================================
message("\n[Q3] Bai-Ng information criteria ...")
V_r <- function(r) {
  if (r == 0) return(sum(Z^2) / (N * Tn))
  Vr <- vecs[, 1:r, drop = FALSE]
  sum((Z - Z %*% Vr %*% t(Vr))^2) / (N * Tn)
}
NT1 <- (N + Tn) / (N * Tn); cmin <- min(N, Tn)
rseq <- 0:rmax; Vvals <- sapply(rseq, V_r)
IC1 <- log(Vvals) + rseq * NT1 * log(1 / NT1)
IC2 <- log(Vvals) + rseq * NT1 * log(cmin)
IC3 <- log(Vvals) + rseq * (log(cmin) / cmin)

baing <- data.frame(r = rseq, Vr = round(Vvals, 5),
                    IC1 = round(IC1, 5), IC2 = round(IC2, 5), IC3 = round(IC3, 5))
cat("\n==== Bai-Ng criteria ====\n"); print(baing)
sel <- c(IC1 = rseq[which.min(IC1)], IC2 = rseq[which.min(IC2)], IC3 = rseq[which.min(IC3)])
cat("\nSelected r:\n"); print(sel)
if (any(sel >= rmax))
  warning("A criterion hit rmax = ", rmax,
          " (corner solution). Consider raising rmax further.")

r_baseline <- as.integer(round(median(sel)))
r <- max(1, r_baseline)                 # Bai-Ng baseline (reported)
R_USE <- min(r, 4L)                     # capped # of factors used downstream
cat("Baseline r (Bai-Ng):", r,
    " | factors used in forecasting/DFM/FAVAR (capped):", R_USE, "\n")

matplot(rseq, cbind(IC1, IC2, IC3), type = "b", pch = 1:3, lty = 1,
        xlab = "r", ylab = "IC", main = "Bai-Ng criteria")
legend("topright", c("IC1", "IC2", "IC3"), pch = 1:3)


## ===========================================================================
## QUESTION 4 - Factor-augmented forecasting (direct h-step, IP growth)
## ===========================================================================
message("\n[Q4] Factor-augmented forecasting ...")
y <- Z[, TARGET_ID]; p <- 3; horizons <- c(1, 3, 6)
pca_factors <- function(Xtr, r) {
  V <- eigen(crossprod(Xtr) / nrow(Xtr), symmetric = TRUE)$vectors[, 1:r, drop = FALSE]
  Xtr %*% V
}
forecast_eval <- function(h, use_factors, rr = R_USE) {
  start_oos <- floor(0.6 * Tn); preds <- act <- rep(NA, Tn)
  for (t0 in start_oos:(Tn - h)) {
    idx <- 1:t0
    Ylags <- embed(y[idx], p + 1); s_seq <- (p + 1):t0
    valid <- s_seq[(s_seq + h) <= t0]
    if (length(valid) < (p + 5)) next
    Yt   <- y[valid + h]
    Xreg <- Ylags[match(valid, s_seq), , drop = FALSE]
    if (use_factors) {
      F_tr <- pca_factors(Z[idx, , drop = FALSE], rr)
      design <- cbind(1, Xreg, F_tr[valid, , drop = FALSE])
    } else design <- cbind(1, Xreg)
    beta <- tryCatch(qr.solve(design, Yt), error = function(e) NULL)
    if (is.null(beta)) next
    ylag_now <- y[t0:(t0 - p)]
    newx <- if (use_factors) c(1, ylag_now, pca_factors(Z[idx, , drop = FALSE], rr)[t0, ])
            else c(1, ylag_now)
    preds[t0 + h] <- as.numeric(crossprod(beta, newx)); act[t0 + h] <- y[t0 + h]
  }
  e <- act - preds; list(mae = mae(e), rmse = rmse(e), n = sum(!is.na(e)))
}
fc <- data.frame()
for (h in horizons) {
  ar <- forecast_eval(h, FALSE); fa <- forecast_eval(h, TRUE)
  fc <- rbind(fc, data.frame(h = h,
    AR_MAE = round(ar$mae, 4),  FA_MAE = round(fa$mae, 4),
    AR_RMSE = round(ar$rmse, 4), FA_RMSE = round(fa$rmse, 4),
    RMSE_ratio = round(fa$rmse / ar$rmse, 3), n = ar$n))
}
cat("\n==== OOS forecast accuracy: IP growth (ratio<1 => factors help) ====\n")
print(fc)
write_out(fc, "04_forecast_accuracy.csv")

barplot(fc$RMSE_ratio, names.arg = paste0("h=", fc$h), ylim = c(0, max(1.2, max(fc$RMSE_ratio))),
        ylab = "RMSE ratio (FA / AR)", main = "Factor gains by horizon")
abline(h = 1, lty = 2)


## ===========================================================================
## QUESTION 5 - Dynamic factor model with Kalman filtering
## ===========================================================================
message("\n[Q5] Dynamic factor model ...")
F_static <- Fhat_all[, 1:R_USE, drop = FALSE]
if (HAS_DFMS) {
  dfm_fit <- dfms::DFM(Z, r = R_USE, p = 1)
  F_smooth   <- as.matrix(dfm_fit$F_qml)   # two-sided Kalman-SMOOTHED
  F_filtered <- as.matrix(dfm_fit$F_2s)    # one-sided two-step Kalman-FILTERED
  ## align signs to the static PCA factors so the comparison plot is readable
  for (j in 1:R_USE) {
    if (cor(F_static[, j], F_smooth[, j],   use = "complete.obs") < 0) F_smooth[, j]   <- -F_smooth[, j]
    if (cor(F_static[, j], F_filtered[, j], use = "complete.obs") < 0) F_filtered[, j] <- -F_filtered[, j]
  }
} else {
  Lambda <- t(solve(crossprod(F_static), crossprod(F_static, Z)))
  F0 <- F_static[-Tn, , drop = FALSE]; F1 <- F_static[-1, , drop = FALSE]
  A  <- t(solve(crossprod(F0), crossprod(F0, F1)))
  Q  <- crossprod(F1 - F0 %*% t(A)) / (Tn - 1)
  H  <- diag(diag(crossprod(Z - F_static %*% t(Lambda)) / Tn), N)
  kalman <- function(X, Lambda, A, Q, H) {
    Tn <- nrow(X); r <- ncol(Lambda)
    a_filt <- a_pred <- matrix(0, Tn, r); P_filt <- P_pred <- vector("list", Tn)
    a_tt <- rep(0, r); P_tt <- diag(r)
    for (t in 1:Tn) {
      ap <- as.vector(A %*% a_tt); Pp <- A %*% P_tt %*% t(A) + Q
      a_pred[t, ] <- ap; P_pred[[t]] <- Pp
      v <- X[t, ] - as.vector(Lambda %*% ap)
      Sm <- Lambda %*% Pp %*% t(Lambda) + H
      K <- Pp %*% t(Lambda) %*% solve(Sm)
      a_tt <- ap + as.vector(K %*% v); P_tt <- Pp - K %*% Lambda %*% Pp
      a_filt[t, ] <- a_tt; P_filt[[t]] <- P_tt
    }
    a_sm <- a_filt
    for (t in (Tn - 1):1) {
      J <- P_filt[[t]] %*% t(A) %*% solve(P_pred[[t + 1]])
      a_sm[t, ] <- a_filt[t, ] + as.vector(J %*% (a_sm[t + 1, ] - a_pred[t + 1, ]))
    }
    list(filtered = a_filt, smoothed = a_sm)
  }
  kf <- kalman(Z, Lambda, A, Q, H)
  F_filtered <- kf$filtered; F_smooth <- kf$smoothed
}

for (j in 1:R_USE) {
  matplot(dates, cbind(F_static[, j], F_filtered[, j], F_smooth[, j]),
          type = "l", lty = 1, col = 1:3, xlab = "", ylab = paste0("Factor ", j),
          main = paste0("Factor ", j, ": static / filtered / smoothed"))
  legend("topleft", c("static PCA", "filtered", "Kalman-smoothed"),
         col = 1:3, lty = 1, bty = "n")
}
rough <- function(M) apply(M, 2, function(c) var(diff(c), na.rm = TRUE))
cat("\n==== Roughness (var of first diffs; lower = smoother) ====\n")
print(round(rbind(static = rough(F_static),
                  smoothed = rough(F_smooth[, 1:R_USE, drop = FALSE])), 4))


## ===========================================================================
## QUESTION 6 - FAVAR and monetary policy impulse responses
## ===========================================================================
message("\n[Q6] FAVAR impulse responses ...")
Fh <- Fhat_all[, 1:R_USE, drop = FALSE]; colnames(Fh) <- paste0("F", 1:R_USE)
cpi  <- as.numeric(raw[, "CPIAUCSL"]); infl <- c(NA, 100 * diff(log(cpi)))
infl <- infl[(length(infl) - Tn + 1):length(infl)]
ffr  <- as.numeric(raw[, "FEDFUNDS"]); ffr <- ffr[(length(ffr) - Tn + 1):length(ffr)]
ip_growth <- Z[, "INDPRO"]

Zdat <- data.frame(Fh, inflation = infl, ip_growth = ip_growth, FFR = ffr)
Zdat <- Zdat[complete.cases(Zdat), ]

lagsel <- VARselect(Zdat, lag.max = 12, type = "const")
p_opt  <- as.integer(lagsel$selection["AIC(n)"])
var_fit <- VAR(Zdat, p = p_opt, type = "const")
cat("Selected lags (AIC):", p_opt, " | VAR stable:", all(roots(var_fit) < 1), "\n")

H <- 48
irf_ffr <- irf(var_fit, impulse = "FFR",
               response = c("FFR", "inflation", "ip_growth", "F1"),
               n.ahead = H, boot = TRUE, runs = 500, ci = 0.68)
plot(irf_ffr)

fevd_res <- fevd(var_fit, n.ahead = H)
cat("\n==== FEVD of IP growth, FFR share at h=12,24,48 ====\n")
print(round(fevd_res$ip_growth[c(12, 24, 48), "FFR"], 3))

message("\nEX2 COMPLETE. CSV tables in: ", normalizePath(OUT_DIR))
