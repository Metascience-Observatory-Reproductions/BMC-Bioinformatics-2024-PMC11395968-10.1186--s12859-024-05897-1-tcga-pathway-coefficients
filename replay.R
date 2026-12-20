# Regenerate the beta coefficients of Tables S17, S26, S27, S29 and S30 in base R.
#
#   Table S17: R's own set.seed(12); rnorm(300, 0, 5).
#   Tables S26-S30: NumPy's RandomState(42).random_sample(), rebuilt inside R. R and NumPy
#   use the same Mersenne Twister; the 624-word state NumPy creates for seed 42 is in
#   mt19937_seed42_state.txt (the file's last line is not part of the state). R's runif()
#   returns each 32-bit word / 2^32, and NumPy builds a double from two words:
#   (floor(w1 / 32) * 2^26 + floor(w2 / 64)) / 2^53.
#
# Run: Rscript replay.R   (reads coefficient_tables.csv; exits with status 1 on any mismatch)

tab <- read.csv("coefficient_tables.csv", check.names = FALSE, colClasses = "character")
names(tab)[names(tab) == "\u03b21"] <- "beta1"
names(tab)[names(tab) == "\u03b22"] <- "beta2"

# ---- NumPy RandomState(42), draws 0-99 ----------------------------------------------------
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
words <- scan("mt19937_seed42_state.txt", quiet = TRUE)[1:624]
signed <- ifelse(words >= 2^31, words - 2^32, words)
.Random.seed <- c(10403L, 624L, as.integer(signed))
w <- runif(200) * 2^32
u <- (floor(w[c(TRUE, FALSE)] / 32) * 2^26 + floor(w[c(FALSE, TRUE)] / 64)) / 2^53
lung <- -10 + 15 * u          # np.random.uniform(-10, 5, 100)
gbm <- -5 + 15 * u            # np.random.uniform(-5, 10, 100)

# ---- R set.seed(12) -----------------------------------------------------------------------
set.seed(12)
z5 <- rnorm(300, 0, 5)

# ---- recipe: (table, row, column) -> value; draws are 0-based, so draw d is element d + 1 ---
gen <- list()
for (r in 1:14) {
  gen[[paste("S26", r, "beta1")]] <- lung[1 + if (r <= 13) 20 + r - 1 else 38]
  gen[[paste("S26", r, "beta2")]] <- lung[1 + if (r <= 13) 40 + r - 1 else 58]
  gen[[paste("S27", r, "beta1")]] <- lung[1 + 60 + r - 1]
  gen[[paste("S27", r, "beta2")]] <- lung[1 + 80 + r - 1]
  gen[[paste("S29", r, "beta1")]] <- gbm[1 + 2 * r]
  gen[[paste("S29", r, "beta2")]] <- gbm[1 + 2 * r + 1]
  gen[[paste("S30", r, "beta1")]] <- gbm[1 + 6 + r - 1]
  gen[[paste("S30", r, "beta2")]] <- gbm[1 + 26 + r - 1]
}
s17 <- c(283, 284, 288:297)
for (k in seq_along(s17)) {
  col <- if (k %% 2 == 1) "beta1" else "beta2"
  gen[[paste("S17", (k + 1) %/% 2, col)]] <- z5[1 + s17[k]]
}
not_counted <- c("S30 2 beta1", "S30 3 beta1", "S30 4 beta1", "S30 12 beta1", "S30 13 beta1",
                 "S30 2 beta2")

ok <- 0; n <- 0
for (i in seq_len(nrow(tab))) {
  for (col in c("beta1", "beta2")) {
    key <- paste(tab$table[i], tab$row[i], col)
    if (is.null(gen[[key]]) || key %in% not_counted) next
    n <- n + 1
    if (abs(as.numeric(tab[[col]][i]) - gen[[key]]) <= 0.0005 + 1e-12) {
      ok <- ok + 1
    } else {
      cat("MISMATCH", key, tab[[col]][i], gen[[key]], "\n")
    }
  }
}
cat(sprintf("%d of %d claimed cells reproduced in R.\n", ok, n))
if (ok != n) quit(status = 1)
