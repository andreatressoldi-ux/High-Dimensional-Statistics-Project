library(data.table)
library(glmnet)
library(R.utils)

set.seed(42)
d <- stars_fluxnorm_clean
label = 'teff'
col_w  <- grep("^w", names(d), value = TRUE)          # columns of the fluxes
lambda <- as.numeric(sub("^w", "", col_w))             # wavelengths [A]

set.seed(42)
idx = sample(1:nrow(d), size = 1000)
train = d[-idx,]
test = d[idx,]

X_train = as.matrix(train[, col_w])
y_train = if (label =='teff') log10(train$teff) else train$logg

X_test = as.matrix(test[, col_w])
y_test = if (label =='teff') log10(test$teff) else test$logg
```
```{r}
dim(X_train)
cat('Ratio: ', dim(X_train)[2]/dim(X_train)[1])

###############################################################################
# BASELINE MODEL
###############################################################################

train_ols <- data.frame(X_train, y = y_train)
test_ols  <- data.frame(X_test, y = y_test)

baseline <- lm(y ~ ., data = train_ols)
s <- summary(baseline)
c(R2 = s$r.squared, adjR2 = s$adj.r.squared, sigma = s$sigma)

par(mfrow = c(2, 2))
plot(baseline)
par(mfrow = c(1, 1))

pred_baseline = predict(baseline, newdata = data.frame(X_test))
pred_null = rep(mean(y_train), length(y_test))

rmse_fun <- function(oss, pre) sqrt(mean((oss - pre)^2))

cat("RMSE Baseline (log10): ", rmse_fun(y_test, pred_baseline), "\n")
cat("RMSE Null (log10):     ", rmse_fun(y_test, pred_null), "\n")
cat("RMSE Baseline (Kelvin):", sqrt(mean((10^y_test - 10^pred_baseline)^2)))

oss_k = 10^y_test
pred_k_baseline = 10^pred_baseline
res_K_baseline = oss_k-pred_k_baseline
res_dex_baseline = y_test-pred_baseline
fascia = cut(oss_k, c(4000,5000,6000,7000,8000,9800))
mae_fascia = round(tapply(abs(res_K_baseline), fascia, mean))
cat("MAE per fascia di Teff [k]:", mae_fascia)

# Bootstrap

boot_compare <- function(y, preds, B = 5000, seed = 42) {
  set.seed(seed)
  n  <- length(y)
  E  <- sapply(preds, function(p) (y - p)^2)            
  EK <- sapply(preds, function(p) (10^y - 10^p)^2)      
  R  <- RK <- matrix(NA_real_, B, ncol(E), dimnames = list(NULL, colnames(E)))
  for (b in 1:B) {
    i <- sample.int(n, n, replace = TRUE)              
    R[b, ]  <- sqrt(colMeans(E[i, , drop = FALSE]))
    RK[b, ] <- sqrt(colMeans(EK[i, , drop = FALSE]))
  }
  ci  <- function(M) t(apply(M, 2, quantile, c(.025, .975)))
  tab <- cbind(sqrt(colMeans(E)), ci(R), sqrt(colMeans(EK)), ci(RK))
  colnames(tab) <- c("RMSE", "lo", "hi", "RMSE_K", "lo_K", "hi_K")
  list(tab = tab, R = R, RK = RK)
}

riassumi_boot <- function(M, stima_orig = NULL, digits = 6) {
  nomi  <- if (!is.null(colnames(M))) colnames(M) else paste0("Mod_", seq_len(ncol(M)))
  media <- unname(colMeans(M))
  sd_b  <- unname(apply(M, 2, sd))
  lo    <- unname(apply(M, 2, quantile, probs = 0.025))
  hi    <- unname(apply(M, 2, quantile, probs = 0.975))
  
  # Se stima_orig è NULL usa la media bootstrap; altrimenti il valore sul campione reale
  risultato <- if (is.null(stima_orig)) media else unname(stima_orig)
  
  data.frame(
    Modello = nomi,
    Result = round(risultato, digits),
    Lower = round(lo, digits),
    Higher = round(hi, digits),
    Dev_Lower  = round(risultato - lo, digits),
    Dev_Higher = round(hi - risultato, digits),
    SD_boot = round(sd_b, digits),
    Formato_CI = sprintf("%.*f [%.*f, %.*f]", digits, risultato, digits, lo, digits, hi),
    Formato_Dev = sprintf("%.*f (-%.*f / +%.*f)", digits, risultato, digits, risultato - lo, digits, hi - risultato),
    stringsAsFactors = FALSE
  )
}


boot_baseline = boot_compare(y_test,list(model = pred_baseline))

tab_RMSE   <- riassumi_boot(boot_baseline$R, digits = 6)
print(tab_RMSE)

tab_K <- riassumi_boot(boot_baseline$RK, digits = 3)
print(tab_K)

###############################################################################
# PCA
###############################################################################

set.seed(42)
pca <- prcomp(X_train, center = TRUE, scale = TRUE)

set.seed(42)
Z_train <- pca$x

var_exp <- pca$sdev^2
pve     <- var_exp / sum(var_exp)   # Proporzione di varianza spiegata
cum_pve <- cumsum(pve)              # Varianza cumulata

# Numero di PC per soglie
cat("PC for 90% of variance:", which(cum_pve >= 0.90)[1], "\n")
cat("PC for 95% of variance:", which(cum_pve >= 0.95)[1], "\n")
cat("PC for 99% of variance:", which(cum_pve >= 0.99)[1], "\n")

set.seed(42)
k_max <- 20
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))

plot(1:k_max, pve[1:k_max] * 100, type = "b", pch = 19, col = "steelblue",
     xlab = "Principal component", ylab = "Explained variance (%)",
     main = "Scree Plot (first 20 PC)")
grid()

plot(1:k_max, cum_pve[1:k_max] * 100, type = "b", pch = 19, col = "darkorange",
     ylim = c(0, 100), xlab = "Number of PC", ylab = "Cumuled variance (%)",
     main = "Cumuled variance")
abline(h = c(90, 95, 99), lty = 2, col = "gray50")
grid()

###############################################################################
# SPARSE PCA
###############################################################################

set.seed(42)
library(sparsepca)
X <- as.matrix(X_train)
X <- X[, apply(X, 2, sd) > 0]

for (a in c(1e-5, 1e-4, 5e-4, 1e-3, 5e-3, 1e-2)) {
  f <- sparsepca::rspca(X, k=5, alpha=a, center=TRUE, scale=TRUE, verbose=FALSE)
  cat("\nalpha =", a, "\n")
  cat("non nulli:", colSums(f$loadings != 0), "\n")
  cat("quota varianza:", sum(f$sdev^2) / ncol(X), "\n")
}
# we select alpha that keep few variables but doesn't loose too much variance w.r.t. alpha=1e-05

set.seed(42)
# we choose alpha = 5e-4
fit <- sparsepca::rspca(X, k=5, alpha=5e-4, center=TRUE, scale=TRUE, verbose=FALSE)

set.seed(42)
# we print the selected columns (non-zero) with relative weights
V <- fit$loadings
rownames(V) <- colnames(X)

for (j in 1:5) {
  v <- V[V[,j] != 0, j]
  cat("\nComponent", j, "-", length(v), "variabili\n")
  print(head(v[order(abs(v), decreasing=TRUE)], 15))
}

# comulated explained variance
cat('explained variance: ', sum(fit$sdev^2)*100/ncol(X_train),'%')

y <- as.numeric(as.character(y_train))
PC <- scale(X) %*% V[,1:2]

pal <- hcl.colors(100, "Viridis")
col_y <- pal[cut(rank(y), 100, labels=FALSE)]   # colori per rango di y

plot(PC, col=adjustcolor(col_y, alpha.f=0.5), pch=19, cex=0.6, xlab="PC1", ylab="PC2", 
     main="Violet = low teff, yellow = high teff")

Z <- scale(X) %*% V
colnames(Z) <- paste0("PC", 1:ncol(Z))
print(cor(Z, y))
print(cor(Z, y, method="spearman"))

par(mfrow=c(2,3))
for (j in 1:ncol(Z)) {
  plot(Z[,j], y, pch=".", xlab=colnames(Z)[j], ylab="y")
  lines(lowess(Z[,j], y), col="red", lwd=2)
}
par(mfrow=c(1,1))

# Projection of train and test set onto the 5-dimensional space given by the first 5 principal components

k <- ncol(V)
pcs <- paste0("PC", 1:k)

cols <- colnames(X_train)
if (nrow(V) != length(cols)) cols <- cols[apply(X_train, 2, sd) > 0]
stopifnot(length(cols) == nrow(V))

Xs  <- scale(X_train[, cols])
Xte <- scale(X_test[, cols], center = attr(Xs, "scaled:center"), scale  = attr(Xs, "scaled:scale"))

proietta <- function(M, L, y) {
  Z <- M %*% L
  colnames(Z) <- pcs
  data.frame(Z, y = y)
}

train_spca <- proietta(Xs,  V, y_train)
test_spca <- proietta(Xte, V, y_test)
dim(train_spca); dim(test_spca)

# Definition of the models
library(mgcv)
library(randomForest)
library(glmnet)

f_gam <- reformulate(sprintf("s(%s)", pcs), response = "y")

modelli <- list(
  Linear  = function(a) lm(y ~ ., data = a),
  GAM     = function(a) gam(f_gam, data = a),
  GAM_int = function(a) gam(y ~ te(PC1, PC3) + te(PC2, PC4) + s(PC5), data = a),
  RF      = function(a) randomForest(y ~ ., data = a, ntree = 300)
)

rmse <- function(oss, pre) sqrt(mean((oss - pre)^2))

set.seed(42)
# Cross Validation
fold <- sample(rep(1:5, length.out = nrow(train_spca)))

cv <- sapply(modelli, function(f)
  sapply(1:5, function(i) {
    m <- f(train_spca[fold != i, ])
    rmse(train_spca$y[fold == i], as.numeric(predict(m, train_spca[fold == i, ])))
  }))

tab_cv <- data.frame(RMSE_CV = colMeans(cv), SD = apply(cv, 2, sd))
tab_cv[order(tab_cv$RMSE_CV), ]
boxplot(cv, ylab = "RMSE", main = "5-fold cross-validation")

final <- modelli[["GAM_int"]](train_spca)
pred  <- as.numeric(predict(final, test_spca))
c(RMSE = rmse(y_test, pred), RMSE_K = rmse(10^y_test, 10^pred))

mae_dex <- mean(abs(y_test - pred))
mae_K   <- mean(abs(10^y_test - 10^pred))
mae_dex
mae_K

oss_k = 10^y_test
pred_k = 10^pred
res_K = oss_k-pred_k
res_dex = y_test-pred
fascia = cut(oss_k, c(4000,5000,6000,7000,8000,9800))
mae_fascia = round(tapply(abs(res_K), fascia, mean))
cat("MAE per fascia di Teff [k]:", mae_fascia)

boot_pca = boot_compare(y_test,list(GAM = pred))

tab_RMSE   <- riassumi_boot(boot_pca$R, digits = 6)
print(tab_RMSE)

tab_K <- riassumi_boot(boot_pca$RK, digits = 3)
print(tab_K)

###############################################################################
# XGBoost
###############################################################################

library(xgboost)

dtrain <- xgb.DMatrix(data = X_train, label = y_train)
dtest  <- xgb.DMatrix(data = X_test,  label = y_test)

set.seed(42)
fold <- sample(rep(1:5, length.out = nrow(X_train)))

folds_list <- lapply(1:5, function(i) which(fold == i))

params <- list(
  objective        = "reg:squarederror",
  eta              = 0.05,    # learning rate
  max_depth        = 4,       # depth of trees (pruning to prevent overfitting)
  subsample        = 0.8,     # ratio of rows per tree
  colsample_bytree = 0.3,     # ratio of columns per tree
  min_child_weight = 5,
  lambda           = 1        # L2 penalty on the leaves
)

set.seed(42)
cv_b <- xgb.cv(params = params, data = dtrain, nrounds = 2000, folds = folds_list, early_stopping_rounds = 50, verbose = 0)

best_n <- which.min(cv_b$evaluation_log$test_rmse_mean)
cv_b$evaluation_log[best_n, ]     # CV RMSE of the best number of trees

set.seed(42)
bst <- xgb.train(params = params, data = dtrain, nrounds = best_n)

pred_xgb <- predict(bst, dtest)
c(RMSE   = sqrt(mean((y_test - pred_xgb)^2)),
  MAE    = mean(abs(y_test - pred_xgb)),
  RMSE_K = sqrt(mean((10^y_test - 10^pred_xgb)^2))) 

mae_dex <- mean(abs(y_test - pred_xgb))
mae_K   <- mean(abs(10^y_test - 10^pred_xgb))
mae_dex
mae_K

oss_k = 10^y_test
pred_k = 10^pred_xgb
res_K = oss_k-pred_k
res_dex = y_test-pred_xgb
fascia = cut(oss_k, c(4000,5000,6000,7000,8000,9800))
mae_fascia = round(tapply(abs(res_K), fascia, mean))
cat("MAE per fascia di Teff [k]:", mae_fascia)

boot_xgb = boot_compare(y_test,list(XGBoost = pred_xgb))

tab_RMSE   <- riassumi_boot(boot_xgb$R, digits = 6)
print(tab_RMSE)

tab_K <- riassumi_boot(boot_xgb$RK, digits = 3)
print(tab_K)

imp <- xgb.importance(model = bst)
head(imp, 15)

# Plot Gain
righe <- c(CaK = 3934.8, CaH = 3969.6, Hd = 4102.9, Gband = 4300.0, Hg = 4341.7,
           Hb = 4862.7, Ha = 6564.6)
nomi_righe <- expression(Ca~K, Ca~H, H*delta, G, H*gamma, H*beta, H*alpha)
riga_testo <- c(0.2, 1.1, 2.0, 0.2, 1.1, 0.2, 0.2)

etichette_righe <- function(cex = 0.7, xlim = NULL) {
  sel <- if (is.null(xlim)) rep(TRUE, length(righe)) else righe >= xlim[1] & righe <= xlim[2]
  abline(v = righe[sel], lty = 2, col = "red")
  mtext(nomi_righe[sel], side = 3, at = righe[sel], line = riga_testo[sel], cex = cex)
}

plot_imp <- function(v, lam, ylab, main = "") {
  op <- par(mar = c(4.5, 4.5, if (main == "") 3.2 else 4.5, 1))
  plot(lam, v, type = "h", col = "gray20",
       xlab = "Wavelength [\u00C5]", ylab = ylab)
  etichette_righe(xlim = range(lam))
  if (main != "") title(main, line = 3.2)
  par(op)
}

names <- colnames(X_train)
lam   <- as.numeric(sub("^w", "", names))
g <- setNames(rep(0, length(names)), names)
g[imp$Feature] <- imp$Gain

plot_imp(g,        lam, ylab = "Gain")          

fin <- lam > 6540 & lam < 6590
plot_imp(g[fin], lam[fin], ylab = "Gain")


set.seed(42)
sub <- sample(nrow(X_train), 2000) # sub-sample for speed
shap <- predict(bst, X_train[sub, ], predcontrib = TRUE)
dim(shap) # 2000 x (p + 1): last column is bias

bias <- shap[, ncol(shap)]
S <- shap[, -ncol(shap)]
colnames(S) <- colnames(X_train)

max(abs(rowSums(shap) - predict(bst, X_train[sub, ])))

# importance of global SHAP = mean absolute value
imp_shap <- colMeans(abs(S))
head(sort(imp_shap, decreasing = TRUE), 15)
plot_imp(imp_shap, lam, ylab = "Mean |SHAP|")      # SHAP
plot_imp(imp_shap[finestra], lam[finestra], ylab = "Mean |SHAP|")

###############################################################################
# P-splines
###############################################################################

library(splines)

# Spline Basis and Penalty

lam <- as.numeric(sub("^w", "", colnames(X_train)))
n_pix <- length(lam)

# integration weights
w <- c(diff(lam)[1], diff(lam))

build_basis <- function(K, deg = 3) {
  nseg  <- K - deg
  dx    <- (max(lam) - min(lam)) / nseg
  knots <- seq(min(lam) - deg * dx, max(lam) + deg * dx, by = dx)
  splineDesign(knots, lam, ord = deg + 1, outer.ok = TRUE)   # n_pix x K
}

# Z = integral of x(lambda) * B_k(lambda)
make_Z <- function(B, X) X %*% (B * w)

# penalty on the second derivative of the coefficients
make_P <- function(K, d = 2) crossprod(diff(diag(K), differences = d))

# estimate for a certain theta (X e y centered inside the function)
fit_pen <- function(Z, y, P, theta) {
  zbar <- colMeans(Z); ybar <- mean(y)
  Zc <- sweep(Z, 2, zbar)
  cc <- solve(crossprod(Zc) + theta * P + 1e-10 * diag(ncol(Z)),
              crossprod(Zc, y - ybar))
  list(coef = as.numeric(cc), zbar = zbar, ybar = ybar)
}

pred_pen <- function(m, Z) as.numeric(m$ybar + sweep(Z, 2, m$zbar) %*% m$coef)

rmse <- function(o, p) sqrt(mean((o - p)^2))

# CV 
cv_pen <- function(Z, y, P, fold, thetas) {
  scala <- mean(diag(crossprod(scale(Z, scale = FALSE))))
  sapply(thetas, function(th)
    sapply(1:5, function(i) {
      tr <- fold != i
      m  <- fit_pen(Z[tr, ], y[tr], P, th * scala)
      rmse(y[!tr], pred_pen(m, Z[!tr, , drop = FALSE]))
    }))
}

# Selection of theta and K
thetas <- 10^seq(-12, 2, length.out = 40)

ris <- list()
for (K in c(80, 120, 200, 300, 400)) {
  B  <- build_basis(K)
  Zt <- make_Z(B, X_train)
  P  <- make_P(K)
  cvm <- cv_pen(Zt, y_train, P, fold, thetas)
  ris[[as.character(K)]] <- list(B = B, Z = Zt, P = P, cv = cvm)
  cat("K =", K, "| RMSE CV min =", min(colMeans(cvm)),
      "| log10(theta) =", log10(thetas[which.min(colMeans(cvm))]), "\n")
}

# selection of the optimal K (we stop when the improvement is no-longer relevant. 
# We cannot just select the minimizing K as the loss is decreasing on K)
Ks       <- as.numeric(names(ris))
cv_means <- sapply(ris, function(r) min(colMeans(r$cv)))

# Percentage of improvement going from Ks[i] to Ks[i+1]
guadagno_rel <- -diff(cv_means) / cv_means[-length(cv_means)]

cat("\nPercentage of improvement per step:\n")
for (i in seq_along(guadagno_rel)) {
  cat(sprintf("  %d -> %d : %.3f%%\n", Ks[i], Ks[i+1], guadagno_rel[i] * 100))
}

tol    <- 0.02 
idx    <- which(guadagno_rel < tol)[1]
K_best <- if (is.na(idx)) max(Ks) else Ks[idx]

best      <- ris[[as.character(K_best)]]
j_opt     <- which.min(colMeans(best$cv))
theta_opt <- thetas[j_opt]
K_best; log10(theta_opt)

plot(log10(thetas), colMeans(best$cv), type = "b", xlab = "log10(relative theta)", ylab = "CV RMSE (log10 teff)", 
     main = paste("Functional regression, K =", K_best))
abline(v = log10(theta_opt), lty = 2, col = "red")

r300  <- ris[["300"]]
j300  <- which.min(colMeans(r300$cv))     
rmse_folds <- r300$cv[, j300]            

cat("K = 300 | log10(theta) =", log10(thetas[j300]), "\n")
cat("RMSE per fold (dex):", round(rmse_folds, 5), "\n")
cat("RMSE CV (dex):", mean(rmse_folds), "\n")
cat("SD tra i fold (dex):", sd(rmse_folds), "\n")

cv_func <- best$cv[, j_opt]     
cv_func; mean(cv_func); sd(cv_func)

# Results
m_final  <- fit_pen(best$Z, y_train, best$P,
                    theta_opt * mean(diag(crossprod(scale(best$Z, scale = FALSE)))))
Z_te     <- make_Z(best$B, X_test)
pred_func <- pred_pen(m_final, Z_te)

c(RMSE   = rmse(y_test, pred_func),
  MAE    = mean(abs(y_test - pred_func)),
  R2     = 1 - sum((y_test - pred_func)^2) / sum((y_test - mean(y_test))^2),
  RMSE_K = rmse(10^y_test, 10^pred_func))

mae_dex <- mean(abs(y_test - pred_func))
mae_K   <- mean(abs(10^y_test - 10^pred_func))
mae_dex
mae_K

oss_k = 10^y_test
pred_k = 10^pred_func
res_K = oss_k-pred_k
res_dex = y_test-pred_func
fascia = cut(oss_k, c(4000,5000,6000,7000,8000,9800))
mae_fascia = round(tapply(abs(res_K), fascia, mean))
cat("MAE per fascia di Teff [k]:", mae_fascia)

boot_func = boot_compare(y_test,list(psplines = pred_func))

tab_RMSE   <- riassumi_boot(boot_func$R, digits = 6)
print(tab_RMSE)

tab_K <- riassumi_boot(boot_func$RK, digits = 3)
print(tab_K)


righe <- c(CaK = 3934.8, CaH = 3969.6, Hd = 4102.9, Gband = 4300.0, Hg = 4341.7,
           Hb = 4862.7, Ha = 6564.6)
nomi_righe <- expression(Ca~K, Ca~H, H*delta, G, H*gamma, H*beta, H*alpha)
riga_testo <- c(0.2, 1.1, 2.0, 0.2, 1.1, 0.2, 0.2)

etichette_righe <- function(cex = 0.7, xlim = NULL) {
  sel <- if (is.null(xlim)) rep(TRUE, length(righe)) else righe >= xlim[1] & righe <= xlim[2]
  abline(v = righe[sel], lty = 2, col = "red")
  mtext(nomi_righe[sel], side = 3, at = righe[sel], line = riga_testo[sel], cex = cex)
}

beta_hat <- as.numeric(best$B %*% m_final$coef)     

op <- par(mar = c(5.1, 4.1, 6, 2.1))              
plot(lam, beta_hat, type = "l", xlab = "Wavelength [A]", ylab = "beta(lambda)")
etichette_righe(xlim = range(lam))
title("Estimated coefficient function", line = 3.5) 
par(op)

contrib <- abs(beta_hat * w) * apply(X_train, 2, sd)
contrib <- contrib / sum(contrib)

op <- par(mar = c(5.1, 4.1, 6, 2.1))
plot(lam, contrib, type = "h", xlab = "Wavelength [A]",
     ylab = "Relative contribution")
etichette_righe(xlim = range(lam))
title("Where the functional model looks", line = 3.5)
par(op)

fin <- lam > 6540 & lam < 6590
par(mfrow = c(1, 2))
plot(lam[fin], beta_hat[fin], type = "l", xlab = "Wavelength [A]", ylab = "beta(lambda)")
etichette_righe(xlim = range(lam[fin]))               # al posto di abline(v = 6562.8)
plot(lam[fin], contrib[fin], type = "h", xlab = "Wavelength [A]", ylab = "Relative contribution")
etichette_righe(xlim = range(lam[fin]))
par(mfrow = c(1, 1))






















