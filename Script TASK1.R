# --- Task 1: Effect of delayed reproduction on λ0 and λ1 ---

# Given parameters
sigma1 <- 0.75
sigma2 <- 0.5
sigma3 <- 0.9
phi3   <- 1.5

# Function to build projection matrix A for a given gamma
build_matrix <- function(gamma) {
  A <- matrix(c(
    sigma1 * (1 - gamma), 0,                   phi3,
    0.1,                  sigma2 * (1 - gamma), 0,
    0,                    sigma2 * gamma,      sigma3
  ), nrow = 3, byrow = TRUE)
  return(A)
}

# Function to compute λ0 (asymptotic growth rate)
compute_lambda0 <- function(A) {
  eigvals <- eigen(A)$values
  lambda0 <- Re(eigvals[which.max(Re(eigvals))])
  return(lambda0)
}

# Function to compute λ1 (transient growth rate)
compute_lambda1 <- function(A, n0) {
  n1 <- A %*% n0
  lambda1 <- sum(n1) / sum(n0)  # using total population size
  return(lambda1)
}

# Range of gamma values
gamma_vals <- seq(0.1, 0.9, by = 0.1)

# Initial population vector (all in stage 1)
n0 <- c(1, 0, 0)

# Empty storage
lambda0_vals <- numeric(length(gamma_vals))
lambda1_vals <- numeric(length(gamma_vals))

# Loop through gamma values
for (i in seq_along(gamma_vals)) {
  g <- gamma_vals[i]
  A <- build_matrix(g)
  lambda0_vals[i] <- compute_lambda0(A)
  lambda1_vals[i] <- compute_lambda1(A, n0)
}

# Create a dataframe for plotting
results <- data.frame(
  gamma = gamma_vals,
  lambda0 = lambda0_vals,
  lambda1 = lambda1_vals
)

print(results)

# --- Plot λ0 and λ1 ---
library(ggplot2)

# Long format for plotting both lines
library(reshape2)
results_long <- melt(results, id.vars = "gamma", variable.name = "Type", value.name = "Value")

ggplot(results_long, aes(x = gamma, y = Value, color = Type, group = Type)) +
  geom_line(size = 1.2) +
  geom_point(size = 2) +
  labs(
    title = expression("Effect of Delayed Reproduction on " * lambda[0] * " and " * lambda[1]),
    x = expression(Gamma ~ "(maturation rate)"),
    y = "Growth rate"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("lambda0" = "blue", "lambda1" = "red"),
                     labels = c(expression(lambda[0]), expression(lambda[1])))
