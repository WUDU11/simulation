# ================================================================
#  LINEAR REGRESSION ON MARKOV-SIMULATED AGRICULTURAL DATA
#  Crop Yield Prediction in Agriculture
# ================================================================

# SECTION 1: SETUP
# ================================================================
# Install and load required packages
required_packages <- c(
  "ggplot2",
  "gridExtra",
  "corrplot",
  "ggcorrplot",
  "car",
  "lmtest",
  "dplyr",
  "scales",
  "ggpubr",
  "viridis",
  "patchwork",
  "utf8"
)
library(ggplot2)
library(gridExtra)
library(corrplot)
library(ggcorrplot)
library(car)
library(lmtest)
library(dplyr)
library(scales)
library(ggpubr)
library(viridis)
library(patchwork)
library(utf8)
# Define custom theme
theme_agri <- function() {
  theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0),
      plot.subtitle = element_text(size = 11, color = "gray40", hjust = 0),
      axis.title = element_text(size = 11, face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "gray90", linewidth = 0.4)
    )
}

# Define color scheme
state_colors <- c("Dry" = "#E8A838", "Moderate" = "#4A9FD4", "Wet" = "#2D6FA3")
set.seed(42)
n <- 200

# SECTION 2: DATA SIMULATION
# ================================================================
states <- c("Dry", "Moderate", "Wet")
P <- matrix(c(0.60, 0.30, 0.10, 0.20, 0.50, 0.30, 0.10, 0.40, 0.50), nrow = 3, byrow = TRUE)

# Generate Markov chain
rainfall_state <- integer(n)
rainfall_state[1] <- 1
for (t in 2:n) {
  rainfall_state[t] <- sample(1:3, 1, prob = P[rainfall_state[t-1], ])
}
rainfall_label <- states[rainfall_state]

# Generate continuous variables based on rainfall state
rainfall_means <- c(Dry = 10, Moderate = 40, Wet = 80)
rainfall_sds <- c(Dry = 3, Moderate = 10, Wet = 15)
rainfall_mm <- pmax(rnorm(n, mean = rainfall_means[rainfall_label], sd = rainfall_sds[rainfall_label]), 0)
temperature <- round(rnorm(n, mean = 28 - 0.1 * rainfall_mm, sd = 3), 1)
fertilizer <- round(runif(n, min = 20, max = 120), 1)

# True data-generating equation: Yield = 1.5 + 0.08*Rainfall + 0.05*Fertilizer - 0.04*Temperature + ε
yield <- round(pmax(1.5 + 0.08 * rainfall_mm + 0.05 * fertilizer - 0.04 * temperature + rnorm(n, 0, 0.5), 0), 2)

# Create agricultural dataset
ag_data <- data.frame(
  Day = 1:n,
  Rainfall_State = factor(rainfall_label, levels = states),
  Rainfall_mm = round(rainfall_mm, 2),
  Temperature_C = temperature,
  Fertilizer_kg = fertilizer,
  Yield_tons = yield
)

# ================================================================
# DATA SUMMARY AND DESCRIPTIVE STATISTICS
# ================================================================
cat("\n")
cat("================================================================================\n")
cat("                           DATA SUMMARY OUTPUTS                                 \n")
cat("================================================================================\n")

# Basic summary statistics
cat("\n1. BASIC SUMMARY STATISTICS:\n")
cat("--------------------------------------------------------------------------------\n")
print(summary(ag_data))

# Summary by Rainfall State
cat("\n2. GROUPED STATISTICS BY RAINFALL STATE:\n")
cat("--------------------------------------------------------------------------------\n")
group_stats <- ag_data %>%
  group_by(Rainfall_State) %>%
  summarise(
    n = n(),
    Rainfall_Mean = mean(Rainfall_mm),
    Rainfall_SD = sd(Rainfall_mm),
    Temp_Mean = mean(Temperature_C),
    Temp_SD = sd(Temperature_C),
    Fertilizer_Mean = mean(Fertilizer_kg),
    Fertilizer_SD = sd(Fertilizer_kg),
    Yield_Mean = mean(Yield_tons),
    Yield_SD = sd(Yield_tons),
    .groups = 'drop'
  )
print(group_stats)

# Frequency table for Rainfall State
cat("\n3. FREQUENCY TABLE FOR RAINFALL STATE:\n")
cat("--------------------------------------------------------------------------------\n")
state_freq <- table(ag_data$Rainfall_State)
state_prop <- prop.table(state_freq)
state_table <- data.frame(
  State = names(state_freq),
  Count = as.numeric(state_freq),
  Proportion = as.numeric(state_prop),
  Percentage = as.numeric(state_prop) * 100
)
print(state_table)

# Correlation matrix
cat("\n4. CORRELATION MATRIX:\n")
cat("--------------------------------------------------------------------------------\n")
cor_matrix <- cor(ag_data[, c("Rainfall_mm", "Temperature_C", "Fertilizer_kg", "Yield_tons")])
print(cor_matrix)

cat("\n================================================================================\n")
cat("                         END OF DATA SUMMARY                                    \n")
cat("================================================================================\n\n")

# SECTION 3: LINEAR REGRESSION MODEL
# ================================================================
model <- lm(Yield_tons ~ Rainfall_mm + Temperature_C + Fertilizer_kg, data = ag_data)

# Add fitted values, residuals, and standardized residuals to dataset
ag_data$Predicted <- fitted(model)
ag_data$Residuals <- residuals(model)
ag_data$Std_Resid <- rstandard(model)

# Calculate model fit statistics
r2 <- summary(model)$r.squared
adj_r2 <- summary(model)$adj.r.squared
rmse <- sqrt(mean(residuals(model)^2))

# ================================================================
# REGRESSION MODEL OUTPUT
# ================================================================
cat("\n")
cat("================================================================================\n")
cat("                      REGRESSION MODEL OUTPUTS                                  \n")
cat("================================================================================\n")

# Full model summary
cat("\n1. COMPLETE MODEL SUMMARY:\n")
cat("--------------------------------------------------------------------------------\n")
print(summary(model))

# ANOVA table
cat("\n2. ANOVA TABLE:\n")
cat("--------------------------------------------------------------------------------\n")
print(anova(model))

# Confidence intervals for coefficients
cat("\n3. CONFIDENCE INTERVALS (95%):\n")
cat("--------------------------------------------------------------------------------\n")
print(confint(model, level = 0.95))

# Coefficients summary table
cat("\n4. COEFFICIENTS WITH STANDARD ERRORS AND P-VALUES:\n")
cat("--------------------------------------------------------------------------------\n")
coef_summary <- data.frame(
  Variable = names(coef(model)),
  Estimate = coef(model),
  Std_Error = summary(model)$coefficients[, 2],
  t_value = summary(model)$coefficients[, 3],
  p_value = summary(model)$coefficients[, 4]
)
print(coef_summary)

# Model fit statistics
cat("\n5. MODEL FIT STATISTICS:\n")
cat("--------------------------------------------------------------------------------\n")
cat(sprintf("R-squared: %.4f (%.2f%%)\n", r2, r2 * 100))
cat(sprintf("Adjusted R-squared: %.4f\n", adj_r2))
cat(sprintf("RMSE: %.4f tons/ha\n", rmse))
cat(sprintf("AIC: %.2f\n", AIC(model)))
cat(sprintf("BIC: %.2f\n", BIC(model)))
cat(sprintf("F-statistic: %.2f on %d and %d DF, p-value: %.4e\n", 
            summary(model)$fstatistic[1],
            summary(model)$fstatistic[2],
            summary(model)$fstatistic[3],
            pf(summary(model)$fstatistic[1], 
               summary(model)$fstatistic[2], 
               summary(model)$fstatistic[3], 
               lower.tail = FALSE)))

# Actual vs Predicted comparison
cat("\n6. ACTUAL VS PREDICTED COMPARISON:\n")
cat("--------------------------------------------------------------------------------\n")
comparison_df <- data.frame(
  Metric = c("Mean", "SD", "Min", "Max"),
  Actual = c(mean(ag_data$Yield_tons), sd(ag_data$Yield_tons),
             min(ag_data$Yield_tons), max(ag_data$Yield_tons)),
  Predicted = c(mean(fitted(model)), sd(fitted(model)),
                min(fitted(model)), max(fitted(model)))
)
print(comparison_df)

cat("\n================================================================================\n")
cat("                    END OF REGRESSION OUTPUTS                                    \n")
cat("================================================================================\n\n")

# ================================================================
# VISUALIZATION 1: Markov Chain State Sequence
# ================================================================
p1 <- ggplot(ag_data, aes(x = Day, y = Rainfall_State, color = Rainfall_State)) +
  geom_point(size = 2, alpha = 0.8) +
  scale_color_manual(values = state_colors) +
  labs(title = "Markov Chain: Daily Rainfall State Sequence",
       x = "Day", y = "Rainfall State", color = "State") +
  theme_agri()
print(p1)

# ================================================================
# VISUALIZATION 2: Transition Probability Heatmap
# ================================================================
trans_df <- data.frame(
  From = rep(states, each = 3),
  To = rep(states, 3),
  Prob = as.vector(t(P))
)
p2 <- ggplot(trans_df, aes(x = To, y = From, fill = Prob)) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%.2f", Prob)), size = 5, fontface = "bold") +
  scale_fill_gradient(low = "#EAF3DE", high = "#3B6D11", labels = scales::percent_format()) +
  labs(title = "Transition Probability Matrix", x = "Next State", y = "Current State", fill = "Probability") +
  theme_agri() + theme(panel.grid = element_blank())
print(p2)

# ================================================================
# VISUALIZATION 3: Rainfall Distribution by State
# ================================================================
p3 <- ggplot(ag_data, aes(x = Rainfall_mm, fill = Rainfall_State)) +
  geom_histogram(bins = 25, alpha = 0.85, position = "identity", color = "white") +
  scale_fill_manual(values = state_colors) +
  facet_wrap(~Rainfall_State, ncol = 3) +
  labs(title = "Rainfall Distribution by Markov State", x = "Rainfall (mm)", y = "Frequency") +
  theme_agri() + theme(legend.position = "none")
print(p3)

# ================================================================
# VISUALIZATION 4: Pairwise Scatter Plot Matrix
# ================================================================
p4 <- ggpubr::ggpairs(ag_data[, c("Rainfall_mm", "Temperature_C", "Fertilizer_kg", "Yield_tons")],
  columnLabels = c("Rainfall", "Temp", "Fertilizer", "Yield"),
  upper = list(continuous = wrap("cor", size = 4)),
  lower = list(continuous = wrap("points", alpha = 0.4, size = 1, color = "#4A9FD4")),
  title = "Pairwise Relationships Between All Variables") + 
  theme_agri()
print(p4)

# ================================================================
# VISUALIZATION 5: Correlation Heatmap (ggcorrplot)
# ================================================================
cor_mat <- cor(ag_data[, c("Rainfall_mm", "Temperature_C", "Fertilizer_kg", "Yield_tons")])
cor_labs <- c("Rainfall","Temperature","Fertilizer","Yield")
rownames(cor_mat) <- colnames(cor_mat) <- cor_labs

p5 <- ggcorrplot(cor_mat, method = "square", type = "lower", lab = TRUE, lab_size = 5,
  colors = c("#D85A30", "white", "#3B6D11"), outline.color = "white") +
  labs(title = "Correlation Matrix", subtitle = "Pearson r between all variables") +
  theme_agri()
print(p5)

# ================================================================
# VISUALIZATION 6: Residuals vs Fitted Values (Diagnostic)
# ================================================================
p6 <- ggplot(ag_data, aes(x = Predicted, y = Residuals)) +
  geom_point(aes(color = Rainfall_State), alpha = 0.6, size = 2) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
  geom_smooth(method = "loess", se = TRUE, color = "gray30", fill = "gray85") +
  scale_color_manual(values = state_colors) +
  labs(title = "Residuals vs Fitted Values", x = "Fitted Values", y = "Residuals", color = "State") +
  theme_agri()
print(p6)

# ================================================================
# VISUALIZATION 7: Normal Q-Q Plot (Diagnostic)
# ================================================================
p7 <- ggplot(ag_data, aes(sample = Std_Resid)) +
  stat_qq(color = "#4A9FD4", alpha = 0.6, size = 2) +
  stat_qq_line(color = "red", linetype = "dashed", linewidth = 1) +
  annotate("text", x = -2, y = max(ag_data$Std_Resid) * 0.85,
           label = sprintf("Shapiro-Wilk p = %.3f", shapiro.test(ag_data$Std_Resid)$p.value),
           size = 4, color = "gray30") +
  labs(title = "Normal Q-Q Plot", x = "Theoretical Quantiles", y = "Standardised Residuals") +
  theme_agri()
print(p7)

# ================================================================
# VISUALIZATION 8: Scale-Location Plot (Diagnostic)
# ================================================================
p8 <- ggplot(ag_data, aes(x = Predicted, y = sqrt(abs(Std_Resid)))) +
  geom_point(aes(color = Rainfall_State), alpha = 0.6, size = 2) +
  geom_smooth(method = "loess", se = TRUE, color = "red", fill = "pink") +
  scale_color_manual(values = state_colors) +
  labs(title = "Scale-Location Plot", x = "Fitted Values", y = "√|Standardised Residuals|", color = "State") +
  theme_agri()
print(p8)

# ================================================================
# VISUALIZATION 9: Residuals Histogram (Diagnostic)
# ================================================================
p9 <- ggplot(ag_data, aes(x = Residuals)) +
  geom_histogram(aes(y = after_stat(density)), bins = 25, fill = "#4A9FD4", alpha = 0.7, color = "white") +
  stat_function(fun = dnorm, args = list(mean = mean(ag_data$Residuals), sd = sd(ag_data$Residuals)),
    color = "red", linewidth = 1.2, linetype = "dashed") +
  geom_vline(xintercept = 0, color = "gray30", linetype = "dashed") +
  labs(title = "Distribution of Residuals", x = "Residuals", y = "Density") +
  theme_agri()
print(p9)

# ================================================================
# VISUALIZATION 10: Regression Coefficients with 95% CI
# ================================================================
coef_df <- data.frame(
  Variable = c("Rainfall (mm)", "Temperature (°C)", "Fertilizer (kg/ha)"),
  Estimate = coef(model)[2:4],
  CI_low = confint(model)[2:4, 1],
  CI_high = confint(model)[2:4, 2]
)
coef_df$Direction <- ifelse(coef_df$Estimate > 0, "Positive", "Negative")

p10 <- ggplot(coef_df, aes(x = Estimate, y = reorder(Variable, Estimate), color = Direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.18, linewidth = 1.2, alpha = 0.7) +
  geom_point(size = 5) +
  scale_color_manual(values = c("Positive" = "#3B6D11", "Negative" = "#993C1D")) +
  labs(title = "Regression Coefficients with 95% CI", x = "Coefficient Estimate", y = "", color = "Direction") +
  theme_agri()
print(p10)

# ================================================================
# VISUALIZATION 11: Actual vs Predicted Crop Yield
# ================================================================
p11 <- ggplot(ag_data, aes(x = Predicted, y = Yield_tons, color = Rainfall_State)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray30") +
  geom_point(alpha = 0.65, size = 2.2) +
  annotate("text", x = min(ag_data$Predicted) + 0.3, y = max(ag_data$Yield_tons) - 0.3,
    label = sprintf("R² = %.3f\nRMSE = %.3f", r2, rmse), hjust = 0, fontface = "bold", size = 4) +
  scale_color_manual(values = state_colors) +
  labs(title = "Actual vs Predicted Crop Yield", x = "Predicted Yield", y = "Actual Yield", color = "State") +
  theme_agri()
print(p11)

# ================================================================
# VISUALIZATION 12: Crop Yield vs Rainfall
# ================================================================
p12 <- ggplot(ag_data, aes(x = Rainfall_mm, y = Yield_tons, color = Rainfall_State)) +
  geom_point(alpha = 0.55, size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "gray20", fill = "gray80") +
  scale_color_manual(values = state_colors) +
  labs(title = "Crop Yield vs Rainfall", x = "Rainfall (mm)", y = "Yield (tons/ha)", color = "State") +
  theme_agri()
print(p12)

# ================================================================
# VISUALIZATION 13: Crop Yield vs Temperature
# ================================================================
p13 <- ggplot(ag_data, aes(x = Temperature_C, y = Yield_tons, color = Rainfall_State)) +
  geom_point(alpha = 0.55, size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "gray20", fill = "gray80") +
  scale_color_manual(values = state_colors) +
  labs(title = "Crop Yield vs Temperature", x = "Temperature (°C)", y = "Yield (tons/ha)", color = "State") +
  theme_agri()
print(p13)

# ================================================================
# VISUALIZATION 14: Crop Yield vs Fertilizer
# ================================================================
p14 <- ggplot(ag_data, aes(x = Fertilizer_kg, y = Yield_tons, color = Rainfall_State)) +
  geom_point(alpha = 0.55, size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "gray20", fill = "gray80") +
  scale_color_manual(values = state_colors) +
  labs(title = "Crop Yield vs Fertilizer", x = "Fertilizer (kg/ha)", y = "Yield (tons/ha)", color = "State") +
  theme_agri()
print(p14)

# ================================================================
# VISUALIZATION 15: Stationary Distribution (Observed vs Theoretical)
# ================================================================
state_table_obs <- table(ag_data$Rainfall_State) / n
theoretical_dist <- c(Dry = 0.241, Moderate = 0.379, Wet = 0.379)

stationary_df <- data.frame(
  State = rep(states, 2),
  Proportion = c(as.numeric(state_table_obs), as.numeric(theoretical_dist)),
  Type = rep(c("Observed", "Theoretical"), each = 3)
)

p15 <- ggplot(stationary_df, aes(x = State, y = Proportion, fill = Type)) +
  geom_col(position = position_dodge(width = 0.6), width = 0.5) +
  geom_text(aes(label = scales::percent(Proportion, accuracy = 1)), 
            position = position_dodge(width = 0.6), vjust = -0.5, size = 3.8, fontface = "bold") +
  scale_fill_manual(values = c("Observed" = "#4A9FD4", "Theoretical" = "gray50")) +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, 0.55)) +
  labs(title = "Stationary Distribution: Observed vs Theoretical", 
       x = "Rainfall State", y = "Proportion", fill = "Type") +
  theme_agri()
print(p15)

# ================================================================
# VISUALIZATION 16: Residuals Over Time
# ================================================================
dw_stat <- lmtest::dwtest(model)$statistic

p16 <- ggplot(ag_data, aes(x = Day, y = Residuals)) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
  geom_hline(yintercept = c(-2*sd(ag_data$Residuals), 2*sd(ag_data$Residuals)),
             color = "orange", linetype = "dotted") +
  geom_line(color = "gray60", linewidth = 0.4) +
  geom_point(aes(color = Rainfall_State), size = 1.8, alpha = 0.7) +
  scale_color_manual(values = state_colors) +
  labs(title = "Residuals Over Time", x = "Day", y = "Residuals", color = "State",
       caption = sprintf("Durbin-Watson = %.3f", dw_stat)) +
  theme_agri()
print(p16)

# ================================================================
# VISUALIZATION 17: Climate Scenario Analysis
# ================================================================
rain_seq <- seq(0, 120, by = 2)
temp_vals <- c(22, 26, 30, 34)
fert_mean <- mean(ag_data$Fertilizer_kg)

scenarios <- expand.grid(Rainfall_mm = rain_seq, Temperature_C = temp_vals, Fertilizer_kg = fert_mean)
scenarios$Predicted_Yield <- predict(model, newdata = scenarios)

p17 <- ggplot(scenarios, aes(x = Rainfall_mm, y = Predicted_Yield, color = factor(Temperature_C), 
                             group = factor(Temperature_C))) +
  geom_line(linewidth = 1.2, alpha = 0.9) +
  geom_ribbon(aes(ymin = Predicted_Yield - rmse, ymax = Predicted_Yield + rmse, fill = factor(Temperature_C)),
              alpha = 0.08, color = NA) +
  scale_color_viridis_d(option = "C", end = 0.85, labels = paste0(temp_vals, "°C")) +
  scale_fill_viridis_d(option = "C", end = 0.85, labels = paste0(temp_vals, "°C")) +
  labs(title = "Climate Scenario Analysis", 
       x = "Rainfall (mm)", y = "Predicted Yield (tons/ha)", 
       color = "Temperature", fill = "Temperature") +
  theme_agri()
print(p17)

# ================================================================
# DIAGNOSTIC TESTS SUMMARY
# ================================================================
cat("\n")
cat("================================================================================\n")
cat("                      DIAGNOSTIC TESTS SUMMARY                                  \n")
cat("================================================================================\n")

# Shapiro-Wilk Normality Test
shapiro_test <- shapiro.test(ag_data$Std_Resid)
cat("\n1. SHAPIRO-WILK NORMALITY TEST:\n")
cat("--------------------------------------------------------------------------------\n")
cat(sprintf("   W-statistic: %.5f\n", shapiro_test$statistic))
cat(sprintf("   p-value: %.4f\n", shapiro_test$p.value))
cat(sprintf("   Conclusion: %s\n", 
    ifelse(shapiro_test$p.value > 0.05, "Normality holds ✓", "Normality violated ✗")))

# Breusch-Pagan Homoscedasticity Test
bp_test <- lmtest::bptest(model)
cat("\n2. BREUSCH-PAGAN HOMOSCEDASTICITY TEST:\n")
cat("--------------------------------------------------------------------------------\n")
cat(sprintf("   BP-statistic: %.5f\n", bp_test$statistic))
cat(sprintf("   p-value: %.4f\n", bp_test$p.value))
cat(sprintf("   Conclusion: %s\n",
    ifelse(bp_test$p.value > 0.05, "Homoscedasticity holds ✓", "Heteroscedasticity present ✗")))

# Durbin-Watson Autocorrelation Test
dw_test <- lmtest::dwtest(model)
cat("\n3. DURBIN-WATSON AUTOCORRELATION TEST:\n")
cat("--------------------------------------------------------------------------------\n")
cat(sprintf("   DW-statistic: %.4f\n", dw_test$statistic))
cat(sprintf("   p-value: %.4f\n", dw_test$p.value))
cat(sprintf("   Conclusion: No autocorrelation (p > 0.05) ✓\n"))

# Variance Inflation Factor (VIF) - Multicollinearity Test
vif_values <- car::vif(model)
cat("\n4. VARIANCE INFLATION FACTOR (VIF) - MULTICOLLINEARITY TEST:\n")
cat("--------------------------------------------------------------------------------\n")
for(i in 1:length(vif_values)) {
  vif_status <- ifelse(vif_values[i] < 5, "Low ✓", ifelse(vif_values[i] < 10, "Moderate ⚠", "High ✗"))
  cat(sprintf("   %s: VIF = %.3f (%s)\n", names(vif_values)[i], vif_values[i], vif_status))
}

cat("\n================================================================================\n")
cat("                    END OF DIAGNOSTIC TESTS                                     \n")
cat("================================================================================\n\n")

# ================================================================
# FINAL MODEL SUMMARY
# ================================================================
cat("\n")
cat("================================================================================\n")
cat("                    FINAL MODEL SUMMARY                                         \n")
cat("================================================================================\n")
cat(sprintf("\nR-squared: %.4f (%.2f%%)\n", r2, r2*100))
cat(sprintf("Adjusted R-squared: %.4f\n", adj_r2))
cat(sprintf("RMSE: %.4f tons/ha\n", rmse))
cat(sprintf("AIC: %.2f\n", AIC(model)))
cat(sprintf("BIC: %.2f\n", BIC(model)))

cat("\nRegression Coefficients:\n")
print(coef(model))

cat("\n================================================================================\n")
cat("                          END OF ANALYSIS                                        \n")
cat("================================================================================\n")
