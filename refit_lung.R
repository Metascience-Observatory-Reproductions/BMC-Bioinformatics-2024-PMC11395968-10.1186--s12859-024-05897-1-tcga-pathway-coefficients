# Refit the LUNG models of Tables S25 (Cox1 column) to S27 with the authors' own code and data.
#
# Needs LUNG.txt from the authors' code repository (linked in the article:
# https://github.com/1LinBo/Survival/tree/main). Download it into the folder given as the
# first argument (default: sources/authors_code), then run
#     Rscript refit_lung.R [folder]
# Writes refit_lung.csv. Base R plus the 'survival' package (shipped with R).
#
# The likelihoods, the training split (set.seed(111); sample(1:n, 0.65 n)) and the random
# restarts (runif(-1, 1) starting values, BFGS) are copied from the authors'
# Exponential-baseline-based-predict.R and Weibull-baseline-based-predict.R. Only the
# timeROC plotting at the end of those scripts is left out.
library(survival)

args <- commandArgs(trailingOnly = TRUE)
folder <- if (length(args) >= 1) args[1] else file.path("sources", "authors_code")
df <- read.table(file.path(folder, "LUNG.txt"), sep = "\t", header = TRUE)
predict_variable <- colnames(df)[2:15]
Randomize_num <- 20

fit_restarts <- function(npar, nll) {
  p_num <- 0
  MPL <- 0
  repeat {
    p0 <- runif(npar, -1, 1)
    res_Random <- try(optim(p0, nll, method = "BFGS", hessian = TRUE), silent = TRUE)
    if (class(res_Random) != "try-error") {
      if (res_Random$convergence == 0 & (min(eigen(res_Random$hessian)$values) > 0)) {
        res <- res_Random
        break
      }
      if (p_num >= Randomize_num) {
        res <- res_Random
        break
      }
      MPL_Random <- -res_Random$value
      p_num <- p_num + 1
      if (MPL_Random > MPL) {
        res <- res_Random
        MPL <- MPL_Random
      }
    }
  }
  res
}

split_train <- function() {
  set.seed(111)
  n <- nrow(df)
  train_indices <- sample(1:n, size = 0.65 * n)
  df[train_indices, ]
}

# ---- exponential-baseline model (Table S26) -----------------------------------------------
train_data <- split_train()
X <- as.matrix(train_data[, predict_variable])
p <- ncol(X)
T1 <- train_data$PFI.time; event1 <- train_data$PFI
T2 <- train_data$OS.time;  event2 <- train_data$OS
Exponential_predict <- function(y) {
  lambda1 <- exp(y[1]); lambda2 <- exp(y[2]); theta <- exp(y[3])
  beta1 <- y[(3 + 1):(3 + p)]; beta2 <- y[(3 + p + 1):(3 + 2 * p)]
  X1 <- as.vector(X %*% beta1); X2 <- as.vector(X %*% beta2)
  r2 <- as.vector(lambda2); R1 <- as.vector(T1 * lambda1); R2 <- as.vector(T2 * lambda2)
  l <- sum(event2 * (log(r2) + X2)) + sum(event2 * (theta + event1)) +
    sum((event1 + theta) * log(theta + R1 * exp(X1))) -
    sum((event1 + event2 + theta) * log(theta + R1 * exp(X1) + R2 * exp(X2)))
  -l
}
res <- fit_restarts(3 + 2 * p, Exponential_predict)
exp_par <- res$par

# ---- Weibull-baseline model (Table S27) ---------------------------------------------------
train_data <- split_train()
X <- as.matrix(train_data[, predict_variable])
T1 <- train_data$PFI.time; event1 <- train_data$PFI
T2 <- train_data$OS.time;  event2 <- train_data$OS
Weibull_predict <- function(y) {
  lambda1 <- exp(y[1]); lambda2 <- exp(y[2]); rio1 <- exp(y[3]); rio2 <- exp(y[4])
  theta <- exp(y[5])
  beta1 <- y[(5 + 1):(5 + p)]; beta2 <- y[(5 + p + 1):(5 + 2 * p)]
  X1 <- as.vector(X %*% beta1); X2 <- as.vector(X %*% beta2)
  r2 <- as.vector(T2^(rio2 - 1) * lambda2 * rio2)
  R1 <- as.vector(T1^rio1 * lambda1); R2 <- as.vector(T2^rio2 * lambda2)
  l <- sum(event2 * (log(r2) + X2)) + sum(event2 * (theta + event1)) +
    sum((event1 + theta) * log(theta + R1 * exp(X1))) -
    sum((event1 + event2 + theta) * log(theta + R1 * exp(X1) + R2 * exp(X2)))
  -l
}
res <- fit_restarts(5 + 2 * p, Weibull_predict)
wei_par <- res$par

# ---- Cox model with the fourteen pathways, whole data set (Table S25, Cox1) ---------------
f <- as.formula(paste("Surv(OS.time, OS) ~", paste(predict_variable, collapse = " + ")))
cox <- summary(coxph(f, data = df))$coefficients

out <- data.frame(
  pathway = predict_variable,
  exp_beta1 = exp_par[4:(3 + p)], exp_beta2 = exp_par[(4 + p):(3 + 2 * p)],
  weibull_beta1 = wei_par[6:(5 + p)], weibull_beta2 = wei_par[(6 + p):(5 + 2 * p)],
  cox1_coef = cox[, "coef"], cox1_p = cox[, "Pr(>|z|)"]
)
write.csv(out, "refit_lung.csv", row.names = FALSE)
cat(sprintf("n = %d patients in LUNG.txt, %d in the training split\n", nrow(df), nrow(train_data)))
cat(sprintf("exponential: lambda1 = %.3f, lambda2 = %.3f, theta = %.3f\n",
            exp(exp_par[1]), exp(exp_par[2]), exp(exp_par[3])))
cat(sprintf("Weibull: lambda1 = %.3f, lambda2 = %.3f, rho1 = %.3f, rho2 = %.3f, theta = %.3f\n",
            exp(wei_par[1]), exp(wei_par[2]), exp(wei_par[3]), exp(wei_par[4]), exp(wei_par[5])))
print(format(out, digits = 4), row.names = FALSE)
