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

my_data <- read.csv("data(5).csv")
mout    <- matrix(NA, nrow=5, ncol=3)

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
  return(c(phi, theta, best_k))
}

#++++++++++++++++++++++++++++++++++++++++++++++++
# Step 2: run the function
#++++++++++++++++++++++++++++++++++++++++++++++++

for (j in 1:5){
  x         <- my_data[(j-1)*2+2]
  y         <- my_data[(j-1)*2+3]
  result    <- manual_fourier_gm(y,x)
  phi       <- result[1]
  mout[j,1] <- phi
  theta     <- result[2]
  mout[j,2] <- theta
  optimal_k <- result[3]
  mout[j,3] <- optimal_k
}
print(mout)
average_theta <- round(mean(mout[, 2], na.rm = TRUE), 4)
average_phi   <- round(mean(mout[, 1], na.rm = TRUE), 4)

cat("Average Long-Run (Theta):", average_theta, "\n")
cat("Average Adjustment (Phi):", average_phi, "\n\n")








