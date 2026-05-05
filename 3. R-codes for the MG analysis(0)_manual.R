#+++++++++++++++++++++++++++++++++++++++
# Step 0: Generate Sample Panel Data
#+++++++++++++++++++++++++++++++++++++++
setwd("C:/R/ardl")

# Install the ardlverse package if you haven't already
# install.packages("ardlverse")

library(tidyr)      # For reshaping the data
library(dplyr)      # For data manipulation

N <- 5    # Number of groups
T <- 200  # Number of time periods

#++++++++++++++++++++++++++++++++++++++++++++++++
# Step 1: Load and Reshape Data
#++++++++++++++++++++++++++++++++++++++++++++++++
my_data <- read.csv("data(5).csv")

# Reshape from wide to long format
panel_data <- my_data %>%
  pivot_longer(
    cols = -Time_Index,
    names_to = c(".value", "state"),
    names_pattern = "([xy])([0-9]+)"
  )

# Convert state to numeric
panel_data$state <- as.numeric(panel_data$state)

#+++++++++++++++++++++++++++++++++++++++
# Step 1: Prepare Lags and Differences
#+++++++++++++++++++++++++++++++++++++++

# We use the standard Error Correction Model (ECM) representation for ARDL(1,1):
# dy_t = intercept + phi * y_{t-1} + delta * x_t + kappa * dx_t + e_t
# where Long-Run Theta = -(delta / phi)

mg_data <- panel_data %>%
  group_by(state) %>%
  mutate(
    dy    = y - lag(y),
    dx    = x - lag(x),
    y_lag = lag(y),
    x_val = x
  ) %>%
  filter(!is.na(dy) & !is.na(dx)) %>% # Drop NA rows caused by lagging
  ungroup()

#+++++++++++++++++++++++++++++++++++++++
# Step 2: Manual MG Loop (OLS per group)
#+++++++++++++++++++++++++++++++++++++++
states <- unique(mg_data$state)

# Vectors to store individual group estimates
theta_list <- numeric(N)
phi_list   <- numeric(N)

for (i in 1:length(states)) {
  group_df <- mg_data %>% filter(state == states[i])

  # Dependent variable matrix (Y)
  Y <- as.matrix(group_df$dy)

  # Independent variables matrix (X)
  # Columns: Intercept, y_{t-1}, x_t, dx_t
  X <- cbind(1, group_df$y_lag, group_df$x_val, group_df$dx)

  # Manual OLS Estimation: Beta_hat = (X'X)^(-1) X'Y
  beta_hat <- solve(t(X) %*% X) %*% t(X) %*% Y

  # Extract the specific coefficients we need:
  # beta_hat[1] is the intercept
  # beta_hat[2] is the coefficient on y_{t-1} (phi_i)
  # beta_hat[3] is the coefficient on x_t (delta_i)

  phi_i   <- beta_hat[2]
  delta_i <- beta_hat[3]

  # Calculate Long-Run Coefficient for group i: Theta_i = - (delta_i / phi_i)
  theta_i <- - (delta_i / phi_i)

  # Store the estimates for this specific state
  phi_list[i]   <- phi_i
  theta_list[i] <- theta_i
}

#+++++++++++++++++++++++++++++++++++++++
# Step 3: Calculate Mean Group Estimates
#+++++++++++++++++++++++++++++++++++++++

# The MG estimator is simply the unweighted average of the group-specific parameters
mg_theta <- mean(theta_list)
mg_phi   <- mean(phi_list)

#+++++++++++++++++++++++++++++++++++++++
# Step 4: View the Results
#+++++++++++++++++++++++++++++++++++++++

cat("\n--- MANUAL MEAN GROUP (MG) ESTIMATION RESULTS ---\n")
cat("Average Long-Run Coefficient (MG Theta):", round(mg_theta, 4), "\n")
cat("Average Speed of Adjustment (MG Phi)   :", round(mg_phi, 4), "\n\n")

cat("Group-Specific Estimates:\n")
for (i in 1:length(states)) {
  cat(sprintf("  State %d : Theta_i = %7.4f | Phi_i = %7.4f\n",
              states[i], theta_list[i], phi_list[i]))
}
