#+++++++++++++++++++++++++++++++++++
# Step 1: set monte carlo simulation
#+++++++++++++++++++++++++++++++++++
# Monte Carlo demonstration of SUR efficiency gain
library(systemfit)
set.seed(123)
reps      <- 1000
T         <- 200
rho       <- 0.8
true_beta <- 2.5
T_obs     <- T
mout1 <- matrix(NA, nrow = reps, ncol = 5)
mout2 <- matrix(NA, nrow = reps, ncol = 5)
mout3 <- matrix(NA, nrow = reps, ncol = 1)
mout4 <- matrix(NA, nrow = reps, ncol = 1)
col_labels      <- c("AR=0","AR=0.5","AR=0,8","AR=0.95","AR=1")
colnames(mout1) <- col_labels
colnames(mout2) <- col_labels

#++++++++++++++++++++++++++++++++++++++++++++++++
# Step 1: fourier gm function
#++++++++++++++++++++++++++++++++++++++++++++++++
manual_fourier_gm <- function(y, x, k_candidates = 1:5) {
  y               <- as.matrix(y)
  N_total         <- nrow(y)
  x               <- as.matrix(x)
  dx              <- diff(x)
  dy              <- diff(y)
  y_lag           <- y[-N_total]
  x_lag           <- x[-N_total]
  t_index         <- 2:N_total
  y               <- y[c(2:N_total)]
  x               <- x[c(2:N_total)]
  
  data <- data.frame(dy = dy,y_lag = y_lag,x_lag = x_lag,dx = dx, t_index = t_index)
  
  # Using AIC to choose optimal frequency K
  best_aic  <- Inf
  best_k    <- NA
  best_beta <- NULL
  
  for (k in k_candidates) {
    # Sin and cos founction
    sin_term <- sin(2 * pi * k * t_index / N_total)
    cos_term <- cos(2 * pi * k * t_index / N_total)
    
    model <- lm(dy ~ y_lag + x_lag + dx + sin_term + cos_term, data = data)
    
    # Check the Akaike Information Criterion (AIC)
    # Lower AIC means a better fitting model!
    current_aic <- AIC(model)
    
    # If this model has the lowest AIC so far, save it as the 'best'
    if (current_aic < best_aic) {
      best_aic <- current_aic
      best_k <- k
      best_model <- model
    }
  }
  
  # 3. Extract parameters from the BEST model for this state
  phi <- coef(best_model)["y_lag"]
  theta <- -(coef(best_model)["x_lag"] / phi)
  
  # 4. Save the results into our storage vectors
  return(list(phi = unname(phi), theta = unname(theta), best_k = best_k))
}

#+++++++++++++++++++++++++++++++++++
# Step 3 simulation loop (1000 reps)
#+++++++++++++++++++++++++++++++++++
phi_x <- c(0.0, 0.3, 0.5, 0.7, 0.8)
for (s in 1:reps) {
  if (s %% 100 == 0) {
    cat("Now replication is", s, "out of", reps, "\n")
    flush.console()
  }
  common_y <- rnorm(T)
  for (j in 1:5) {
    u_x <- rnorm(T)
    x <- numeric(T)
    x[1] <- u_x[1]
    for (t in 2:T) {
      x[t] <- phi_x[j] * x[t - 1] + u_x[t]
    }
    # Optional: demean x so it is clearly stationary around zero
    x <- x - mean(x)
    u_y <- sqrt(rho) * common_y + sqrt(1 - rho) * rnorm(T)
    y <- cumsum(u_y)
    results <- manual_fourier_gm(y, x, k_candidates = 1:5)
    mout1[s, j] <- results$phi
    mout2[s, j] <- results$theta
    mout3[s,1]  <- round(mean(mout1[s,], na.rm = TRUE), 4)
    mout4[s,1]  <- round(mean(mout2[s,], na.rm = TRUE), 4)
  }
}

#++++++++++++++++++++++++++++++++++++++++++++++++
# Step 4: Report the Findings
#++++++++++++++++++++++++++++++++++++++++++++++++
# Define upper-tail significance levels
alpha_levels <- c(0.01, 0.025, 0.05, 0.10, 0.50, 0.90, 0.95, 0.975, 0.99)

# Calculate the quantiles for all 5 equations at once
# apply(matrix, 2, ...) means "calculate this for every column"
crit_vals_alpha <- apply(mout3, 2, quantile, probs = alpha_levels, na.rm = TRUE)
crit_vals_theta <- apply(mout4, 2, quantile, probs = alpha_levels, na.rm = TRUE)

# Convert to a clean data frame
results_table_alpha <- data.frame(crit_vals_alpha)
results_table_theta <- data.frame(crit_vals_theta)


# Exactly 4 row names for the 4 significance levels
rownames(results_table_alpha) <- c("1%", "2.5%", "5%", "10%", "50%",
                             "90%", "95%", "97.5%", "99%")
rownames(results_table_theta) <- c("1%", "2.5%", "5%", "10%", "50%",
                                   "90%", "95%", "97.5%", "99%")

print("Monte Carlo Simulation Complete! GM Critical Values:")
print(round(results_table_alpha, 3))
print(round(results_table_theta, 3))
