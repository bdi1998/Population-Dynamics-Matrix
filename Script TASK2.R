# --- Task 2: Iteroparity vs. Semelparity ---
# Parameters
sigma1 <- 0.75
sigma2 <- 0.5
gamma  <- 0.1
phi3   <- 1.5

# Fixed elements from given parameters
a <- sigma1 * (1 - gamma)   # Stage 1 survival in Stage 1
d <- sigma2 * (1 - gamma)   # Stage 2 survival in Stage 2
c <- 0.1                    # Stage 1 -> Stage 2 transition
e <- sigma2 * gamma         # Stage 2 -> Stage 3 transition

# Function to build projection matrix A for a given sigma3
build_matrix <- function(sigma3) {
  A <- matrix(c(
    a,   0,   phi3,
    c,   d,   0,
    0,   e,   sigma3
  ), nrow = 3, byrow = TRUE)
  return(A)
}

# Function to compute lambda0 (dominant eigenvalue)
compute_lambda0 <- function(A) {
  eigvals <- eigen(A)$values
  lambda0 <- Re(eigvals[which.max(Re(eigvals))])
  return(lambda0)
}

# Function to compute lambda1 (transient growth rate)
compute_lambda1 <- function(A, n0) {
  n1 <- A %*% n0
  lambda1 <- sum(n1) / sum(n0)  # Total pop size after 1 step / initial size
  return(lambda1)
}

# Range of sigma3 values from semelparous to iteroparous
sigma3_vals <- seq(0.1, 0.9, by = 0.1)

# Initial population vector (all in stage 1)
n0 <- c(1, 0, 0)

# Empty storage
lambda0_vals <- numeric(length(sigma3_vals))
lambda1_vals <- numeric(length(sigma3_vals))

# Loop through sigma3 values
for (i in seq_along(sigma3_vals)) {
  s3 <- sigma3_vals[i]
  A  <- build_matrix(s3)
  lambda0_vals[i] <- compute_lambda0(A)
  lambda1_vals[i] <- compute_lambda1(A, n0)
}

# Combine results into a dataframe
results <- data.frame(
  sigma3 = sigma3_vals,
  lambda0 = lambda0_vals,
  lambda1 = lambda1_vals
)
print(results)

# --- Plotting ---
library(ggplot2)

ggplot(results, aes(x = sigma3)) +
  geom_line(aes(y = lambda0, color = "lambda0"), size = 1.2) +
  geom_point(aes(y = lambda0, color = "lambda0"), size = 2) +
  geom_hline(aes(yintercept = lambda1_vals[1], color = "lambda1"),
             linetype = "dashed", size = 1) +
  scale_color_manual(
    values = c("lambda0" = "blue", "lambda1" = "red"),
    labels = c(expression(lambda[0]), expression(lambda[1]))
  ) +
  labs(
    title = expression("Effect of Adult Survival (" * sigma[3] * ") on " * lambda[0] * " and " * lambda[1]),
    x = expression(sigma[3] ~ "(adult survival)"),
    y = "Growth rate",
    color = "Rate type"
  ) +
  theme_minimal()