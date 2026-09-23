# -----------------------------------------------------------
#  Load required packages
# -----------------------------------------------------------
# 'survival' provides survival analysis functions
# 'survminer' gives nice plotting tools for survival curves
# install.packages("survival")
# install.packages("survminer")

library(survival)
library(survminer)

# -----------------------------------------------------------
#  1. Simulate dataset
# -----------------------------------------------------------
set.seed(123)  # for reproducibility
n <- 60        # number of mice

# Define treatment groups: Smoking only vs Smoking + LPS
treatment <- sample(c("Smoking", "Smoking+LPS"), n, replace = TRUE)

# Generate baseline survival times (weeks to COPD symptoms)
# Exponential distribution: mean survival time ~ 15 weeks
baseline_time <- rexp(n, rate = 1/15)

# Initialize vectors to hold simulated times and event status
time_weeks <- numeric(n)
status <- numeric(n)

for (i in 1:n) {
  if (treatment[i] == "Smoking+LPS") {
    # Mice exposed to LPS develop COPD symptoms earlier
    t <- baseline_time[i] * 0.5  
  } else {
    # Smoking-only group has slower onset
    t <- baseline_time[i] * 1.0  
  }
  
  # Randomly censor ~30% of mice (did not develop COPD by study end)
  if (runif(1) < 0.3) {
    status[i] <- 0              # 0 = censored (no event observed)
    t <- min(t, runif(1, 8, 20))# censoring time between 8–20 weeks
  } else {
    status[i] <- 1              # 1 = event occurred (COPD symptoms)
  }
  
  time_weeks[i] <- t
}

# Build final dataset
df <- data.frame(
  mouse_id = 1:n,
  time_weeks = time_weeks,   # time until COPD onset or censoring
  status = status,           # event indicator (1=event, 0=censored)
  treatment = factor(treatment, levels=c("Smoking","Smoking+LPS"))
)

head(df)   # preview first rows

# -----------------------------------------------------------
#  2. Kaplan-Meier survival curves
# -----------------------------------------------------------
# Fit survival model stratified by treatment group
fit <- survfit(Surv(time_weeks, status) ~ treatment, data = df)

# Plot survival curves
ggsurvplot(
  fit, data = df,
  pval = TRUE,           # show log-rank test p-value
  conf.int = TRUE,       # show confidence intervals
  risk.table = TRUE,     # show number of mice at risk over time
  xlab = "Weeks of smoke exposure",
  ylab = "Probability of being symptom-free",
  title = "Kaplan-Meier: COPD onset in mice (Smoking vs Smoking+LPS)"
)

# Interpretation:
# - Curves show probability of mice remaining COPD-free over time
# - Steeper drop = faster onset of COPD symptoms
# - Median survival times can be read from curves

# -----------------------------------------------------------
#  3. Log-rank test
# -----------------------------------------------------------
# Statistical test to compare survival distributions between groups
survdiff(Surv(time_weeks, status) ~ treatment, data = df)

# -----------------------------------------------------------
#  4. Cox proportional hazards model
# -----------------------------------------------------------
# Fit Cox model to quantify risk (hazard ratio)
cox_model <- coxph(Surv(time_weeks, status) ~ treatment, data = df)
summary(cox_model)

# Interpretation:
# - Hazard Ratio (HR) > 1 for "Smoking+LPS" means higher risk of COPD onset
# - Example: HR = 3 → at any given week, Smoking+LPS mice are 3x more likely
#   to develop COPD symptoms compared with Smoking-only mice

# -----------------------------------------------------------
#  5. Check proportional hazards assumption
# -----------------------------------------------------------
cox_check <- cox.zph(cox_model)
print(cox_check)   # global and variable-level tests
plot(cox_check)    # visual check of Schoenfeld residuals

# Interpretation:
# - p > 0.05 = proportional hazards assumption holds
# - If violated, consider time-varying covariates or alternative models
