# --- Task 3: Density dependence with Ricker fertility ---

# Parameters
sigma1 <- 0.75
sigma2 <- 0.5
gamma  <- 0.1
phi3   <- 1.5  # baseline fertility

# Fixed matrix components
a <- sigma1 * (1 - gamma)   # stage 1 survival staying in stage 1
d <- sigma2 * (1 - gamma)   # stage 2 survival staying in stage 2
c <- 0.1                    # stage 1 -> stage 2
e <- sigma2 * gamma         # stage 2 -> stage 3

# Function to build density-dependent projection matrix A(N)
build_matrix <- function(sigma3, N) {
  phi_N <- phi3 * exp(-N)   # Ricker fertility
  A <- matrix(c(
    a,    0,     phi_N,
    c,    d,     0,
    0,    e,     sigma3
  ), nrow = 3, byrow = TRUE)
  return(A)
}

# Function to compute dominant eigenvalue (λ) for given sigma3 and N
compute_lambda <- function(sigma3, N) {
  eigvals <- eigen(build_matrix(sigma3, N))$values
  lambda0 <- Re(eigvals[which.max(Re(eigvals))])
  return(lambda0)
}

# Simulation function
simulate_dynamics <- function(sigma3, n0, T_max) {
  n <- n0
  N_vals <- numeric(T_max)
  for (t in 1:T_max) {
    N <- sum(n)
    N_vals[t] <- N
    A <- build_matrix(sigma3, N)
    n <- A %*% n
  }
  return(N_vals)
}

# Initial population vector
n0 <- c(10, 0, 0)   # start with 10 juveniles

# Simulate for both life histories
T_max <- 50
N_semel <- simulate_dynamics(sigma3 = 0.1, n0, T_max)
N_iter  <- simulate_dynamics(sigma3 = 0.9, n0, T_max)

# --- Plot 1: Time series ---
library(ggplot2)
time_df <- data.frame(
  Time = rep(1:T_max, 2),
  N = c(N_semel, N_iter),
  Strategy = rep(c("Semelparous (σ3=0.1)", "Iteroparous (σ3=0.9)"), each = T_max)
)

p1 <- ggplot(time_df, aes(x = Time, y = N, color = Strategy)) +
  geom_line(size = 1.2) +
  labs(title = "Population Size Over Time (Ricker fertility)",
       x = "Time step", y = "Total population size N") +
  theme_minimal()

# --- Plot 2: λ(N) vs N ---
N_seq <- seq(0, 50, by = 1)
lambda_semel <- sapply(N_seq, function(N) compute_lambda(0.1, N))
lambda_iter  <- sapply(N_seq, function(N) compute_lambda(0.9, N))

lambda_df <- data.frame(
  N = rep(N_seq, 2),
  Lambda = c(lambda_semel, lambda_iter),
  Strategy = rep(c("Semelparous (σ3=0.1)", "Iteroparous (σ3=0.9)"), each = length(N_seq))
)

p2 <- ggplot(lambda_df, aes(x = N, y = Lambda, color = Strategy)) +
  geom_line(size = 1.2) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(title = expression(lambda(N) ~ " vs Total Population Size"),
       x = "Total population size N", y = expression(lambda(N))) +
  theme_minimal()

# Display plots
print(p1)
print(p2)
