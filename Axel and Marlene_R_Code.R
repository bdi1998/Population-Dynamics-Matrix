# ========================================================================
# TASK 1: Delayed reproduction - effect on λ₀ (asymptotic) and λ₁ (transient)
# ========================================================================
rm(list = ls())

# Parameters
sigma1 <- 0.75 
sigma3 <- 0.9
phi3 <- 1.5
sigma2 <- 0.5
gamma_seq <- seq(0.01, 1, by = 0.01)

# Storage
lambda0 <- numeric(length(gamma_seq)) 
lambda1 <- numeric(length(gamma_seq))

# Loop over γ
for (i in seq_along(gamma_seq)) {
  gamma <- gamma_seq[i]
  A <- matrix(c(
    sigma1 * (1 - gamma), 0, phi3,
    0.1, sigma2 * (1 - gamma), 0,
    0, sigma2 * gamma, sigma3
  ), nrow = 3, byrow = TRUE)
  
  ev <- eigen(A)$values
  mag <- Mod(ev)
  ord <- order(mag, decreasing = TRUE)
  lambda0[i] <- mag[ord[1]]  # Dominant
  lambda1[i] <- mag[ord[2]]  # Subdominant
}

# Plot λ₀ and λ₁ vs γ in one figure
par(mfrow = c(1, 2))
plot(gamma_seq, lambda0, type = "l", col = "blue", lwd = 2,
     xlab = "Maturation rate (γ)", ylab = expression(lambda[0]),
     main = expression("Asymptotic dynamics " (lambda[0])))
plot(gamma_seq, lambda1, type = "l", col = "red", lwd = 2,
     xlab = "Maturation rate (γ)", ylab = expression("|" * lambda[1] * "|"),
     main = expression("Transient dynamics " (lambda[1])))

# ========================================================================
# TASK 2: Iteroparity (σ₃) - effect on λ₀ and λ₁
# ========================================================================
gamma_val <- 0.1
sigma3_seq <- seq(0.01, 0.99, by = 0.01)
lambda0 <- lambda1 <- numeric(length(sigma3_seq))

for (i in seq_along(sigma3_seq)) {
  sigma3 <- sigma3_seq[i]
  A <- matrix(c(
    sigma1 * (1 - gamma_val), 0, phi3,
    0.1, sigma2 * (1 - gamma_val), 0,
    0, sigma2 * gamma_val, sigma3
  ), nrow = 3, byrow = TRUE)
  
  ev <- eigen(A)$values
  mag <- Mod(ev)
  ord <- order(mag, decreasing = TRUE)
  lambda0[i] <- mag[ord[1]]
  lambda1[i] <- mag[ord[2]]
}

# Plot λ₀ and λ₁ vs σ₃ in one figure
par(mfrow = c(1, 2))
plot(sigma3_seq, lambda0, type = "l", col = "blue", lwd = 2,
     xlab = expression(sigma[3]), ylab = expression(lambda[0]),
     main = expression("Asymptotic dynamics " (lambda[0])))
plot(sigma3_seq, lambda1, type = "l", col = "red", lwd = 2,
     xlab = expression(sigma[3]), ylab = expression("|" * lambda[1] * "|"),
     main = expression("Transient dynamics " (lambda[1])))

# ========================================================================
# TASK 3: Density dependence with Ricker function
# ========================================================================
project_pop <- function(sigma3, n0, tmax = 200) {
  n <- matrix(0, nrow = 3, ncol = tmax + 1)
  n[, 1] <- n0
  N_t <- numeric(tmax + 1)
  N_t[1] <- sum(n0)
  
  for (t in 1:tmax) {
    phi3_t <- 1.5 * exp(-N_t[t])  # Ricker model
    A <- matrix(c(
      sigma1 * (1 - gamma_val), 0, phi3_t,
      0.1, sigma2 * (1 - gamma_val), 0,
      0, sigma2 * gamma_val, sigma3
    ), nrow = 3, byrow = TRUE)
    n[, t + 1] <- A %*% n[, t]
    N_t[t + 1] <- sum(n[, t + 1])
  }
  return(N_t)
}

# Initial population
n0 <- c(100, 10, 10)

# Semelparous and iteroparous cases
N_semel <- project_pop(sigma3 = 0.1, n0)
N_iter  <- project_pop(sigma3 = 0.9, n0)

# Plot trajectories in two separate figures
par(mfrow = c(1, 2))  # 1 row, 2 columns

# Semelparous
plot(0:200, N_semel, type = "l", log = "y", col = "blue", lwd = 2,
     xlab = "Time", ylab = "Population size N (log scale)",
     main = "Semelparous (σ3 = 0.1)")

# Iteroparous
plot(0:200, N_iter, type = "l", log = "y", col = "red", lwd = 2,
     xlab = "Time", ylab = "Population size N (log scale)",
     main = "Iteroparous (σ3 = 0.9)")

# Reset plotting layout
par(mfrow = c(1, 1))

