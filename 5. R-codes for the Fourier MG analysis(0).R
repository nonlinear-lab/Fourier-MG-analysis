#+++++++++++++++++++++++++++++++++++++++
# Step 0: dorking directory and library
#+++++++++++++++++++++++++++++++++++++++
setwd("C:/R/ardl")
# install.packages("plm")
# Load the library
library(plm)
library(tidyr) # For reshaping the data
library(dplyr) # For data manipulation

#++++++++++++++++++++++++++++++++++++++++++++++++
# step1; estimation static model
#++++++++++++++++++++++++++++++++++++++++++++++++
my_data <- read.csv("data(5).csv")

panel_data <- my_data %>%
  pivot_longer(
    cols = -Time_Index,                  # Pivot all columns except Time_Index
    names_to = c(".value", "state"),     # Split the column names into variable (x/y) and state ID (1-5)
    names_pattern = "([xy])([0-9]+)"     # Regex: letters 'x' or 'y' go to .value, numbers go to 'state'
  )
  best_k_table <- data.frame(
  state = c(1, 2, 3, 4, 5),
  k = c(3, 3, 3, 3, 1)
  )

  # Convert state to a factor/numeric if needed
panel_data$state <- as.numeric(panel_data$state)
panel_data <- panel_data %>%
  left_join(best_k_table, by = "state") %>%
  group_by(state) %>%
  mutate(
    dy = y - lag(y),
    dx = x - lag(x),
    y_lag = lag(y),
    x_lag = lag(x),
    t = row_number(),
    T_obs = n(),
    sin_term = sin(2 * pi * k * t / T_obs),
    cos_term = cos(2 * pi * k * t / T_obs)
  ) %>%
  na.omit() %>%
  ungroup()

p_data <- pdata.frame(panel_data, index = c("state", "Time_Index"))

mg_ecm <- pmg(
  dy ~ y_lag + x_lag + dx + sin_term + cos_term,
  data = p_data,
  model = "mg"
)

summary(mg_ecm)

cat("\n======================================================\n")
cat("   RESULTS 1: STATIC MEAN GROUP MODEL (No Dynamics)   \n")
cat("======================================================\n")
print(summary(mg_ecm))
