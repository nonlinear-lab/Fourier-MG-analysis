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

#++++++++++++++++++++++++++++++++++++++++++++++++
# Step 2: Base Data Preparation
#++++++++++++++++++++++++++++++++++++++++++++++++
# first differences and lags first,
mg_data <- panel_data %>%
  group_by(state) %>%
  mutate(
    dy = y - lag(y),
    dx = x - lag(x),
    y_lag = lag(y),
    x_lag = lag(x),
    t = row_number(),
    T_obs = n()
  ) %>%
  na.omit()

#++++++++++++++++++++++++++++++++++++++++++++++++
# Step 3: Optimal Fourier MG Loop
#++++++++++++++++++++++++++++++++++++++++++++++++
states <- unique(mg_data$state)
num_states <- length(states)

# Empty storage vectors to hold our final results
phi_list <- numeric(num_states)
theta_list <- numeric(num_states)
best_k_list <- numeric(num_states)

cat("Searching for Optimal Fourier Frequencies... \n")

for (i in 1:num_states) {

  # 1. Isolate the data for this specific state
  group_df <- mg_data %>% filter(state == states[i])

  # Variables to keep track of the best performing model
  best_aic <- Inf
  best_k <- 1
  best_model <- NULL

  # 2. The Frequency Search Loop! Test k from 1 to 5
  for (k in 1:5) {

    # Generate the sine and cosine for this specific 'k'
    temp_df <- group_df %>%
      mutate(
        sin_term = sin(2 * pi * k * t / T_obs),
        cos_term = cos(2 * pi * k * t / T_obs)
      )

    # Run the ARDL ECM Model
    model <- lm(dy ~ y_lag + x_lag + dx + sin_term + cos_term, data = temp_df)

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
  phi_i <- coef(best_model)["y_lag"]
  theta_i <- -(coef(best_model)["x_lag"] / phi_i)

  # 4. Save the results into our storage vectors
  phi_list[i] <- phi_i
  theta_list[i] <- theta_i
  best_k_list[i] <- best_k
}

#++++++++++++++++++++++++++++++++++++++++++++++++
# Step 4: Print the Optimal Findings
#++++++++++++++++++++++++++++++++++++++++++++++++
cat("\n======================================================\n")
cat(" --- OPTIMAL FOURIER MEAN GROUP (MG) RESULTS --- \n")
cat("======================================================\n")
cat("Average Long-Run (Theta):", round(mean(theta_list), 4), "\n")
cat("Average Adjustment (Phi) :", round(mean(phi_list), 4), "\n\n")

cat("State-Specific Results & Optimal Frequencies:\n")
for (i in 1:num_states) {
  cat("  State", states[i],
      ": Optimal k =", best_k_list[i],
      " | Theta_i =", round(theta_list[i], 4),
      " | Phi_i =", round(phi_list[i], 4), "\n")
}
