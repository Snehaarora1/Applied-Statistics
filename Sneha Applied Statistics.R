install.packages("moments")
library(moments)

# ------------------------------------------------
# STEP 1: IMPORT DATA
# ------------------------------------------------

# --- Temperature data (NASA GISTEMP) ---
temp_raw <- read.csv("GLB.Ts+dSST.csv", skip = 1, na.strings = "***")
# skip = 1 skips the "Land-Ocean: Global Means" title row
# na.strings = "***" converts NASA's missing-data marker to NA

temp <- data.frame(
  Year = temp_raw$Year,
  Temp_Anomaly = as.numeric(temp_raw$J.D)   # J-D = annual mean anomaly
)
temp <- na.omit(temp)   # remove years with no complete annual value

# --- CO2 data (Our World in Data) ---
co2_raw <- read.csv("owid-co2-data.csv")
co2 <- co2_raw[co2_raw$country == "World", c("year", "co2")]
colnames(co2) <- c("Year", "CO2")
co2 <- na.omit(co2)

# ------------------------------------------------
# STEP 2: MERGE DATASETS
# ------------------------------------------------

combined <- merge(temp, co2, by = "Year")
# inner join keeps only years present in BOTH datasets

cat("Combined dataset spans:", min(combined$Year), "-", max(combined$Year), "\n")
cat("Number of observations:", nrow(combined), "\n")
str(combined)

# ------------------------------------------------
# STEP 3: CHECK FOR NORMALITY
# ------------------------------------------------

# --- 3a. Summary statistics ---
summary(combined$Temp_Anomaly)
summary(combined$CO2)
sd(combined$Temp_Anomaly)
sd(combined$CO2)
skewness(combined$Temp_Anomaly)
skewness(combined$CO2)
# Skewness close to 0 = symmetric; beyond ±1 = notably skewed

# --- 3b. Histograms (visual shape check) ---
par(mfrow = c(1, 2))   # side-by-side plots

hist(combined$Temp_Anomaly,
     main = "Temperature Anomaly Distribution",
     xlab = "Temperature anomaly (°C)",
     col = "steelblue", breaks = 20)

hist(combined$CO2,
     main = "CO2 Emissions Distribution",
     xlab = "CO2 (million tonnes)",
     col = "coral", breaks = 20)

par(mfrow = c(1, 1))   # reset plotting layout

# --- 3c. Q-Q plots (compare to theoretical normal quantiles) ---
par(mfrow = c(1, 2))

qqnorm(combined$Temp_Anomaly, main = "Q-Q Plot: Temperature Anomaly")
qqline(combined$Temp_Anomaly, col = "red")

qqnorm(combined$CO2, main = "Q-Q Plot: CO2 Emissions")
qqline(combined$CO2, col = "red")

par(mfrow = c(1, 1))

# --- 3d. Shapiro-Wilk formal normality test ---
# H0: data IS normally distributed
# H1: data is NOT normally distributed
# p < 0.05 => reject H0 => not normal

shapiro.test(combined$Temp_Anomaly)
shapiro.test(combined$CO2)

# --- 3e. Boxplots (check for outliers/spread) ---
par(mfrow = c(1, 2))

boxplot(combined$Temp_Anomaly, col = "steelblue",
        main = "Temperature Anomaly", ylab = "°C")

boxplot(combined$CO2, col = "coral",
        main = "CO2 Emissions", ylab = "Million tonnes")

par(mfrow = c(1, 1))

# ================================================
# STEP 4: HYPOTHESIS TEST - PRE-1980 vs POST-1980
# ================================================

# --- 4a. Split into two era groups ---
pre_1980  <- combined$Temp_Anomaly[combined$Year < 1980]
post_1980 <- combined$Temp_Anomaly[combined$Year >= 1980]

cat("Pre-1980 years:", length(pre_1980), "\n")
cat("Post-1980 years:", length(post_1980), "\n")

# --- 4b. Check normality WITHIN each group separately ---
shapiro.test(pre_1980)
shapiro.test(post_1980)

par(mfrow = c(1, 2))
qqnorm(pre_1980, main = "Q-Q Plot: Pre-1980")
qqline(pre_1980, col = "red")
qqnorm(post_1980, main = "Q-Q Plot: Post-1980")
qqline(post_1980, col = "red")
par(mfrow = c(1, 1))

# --- 4c. Descriptive stats per group ---
cat("Pre-1980  - Mean:", mean(pre_1980), " SD:", sd(pre_1980), "\n")
cat("Post-1980 - Mean:", mean(post_1980), " SD:", sd(post_1980), "\n")

par(mfrow = c(1, 2))
boxplot(pre_1980, post_1980,
        names = c("Pre-1980", "Post-1980"),
        col = c("steelblue", "coral"),
        main = "Temperature Anomaly by Era",
        ylab = "Temperature anomaly (°C)")
par(mfrow = c(1, 1))

# --- 4d. Check equal variances (needed to choose t-test type) ---
var.test(pre_1980, post_1980)
# H0: variances are equal
# p < 0.05 => variances are NOT equal => use Welch's t-test (var.equal = FALSE)

# --- 4e. Run the parametric t-test ---
t.test(pre_1980, post_1980, var.equal = FALSE)   # Welch's

# ------------------------------------------------
# --- 4f. NON-PARAMETRIC ROBUSTNESS CHECK: WILCOXON RANK-SUM TEST ---
# ------------------------------------------------
# Since the POOLED (combined, non-era-split) temperature data failed
# the Shapiro-Wilk normality test in Step 3, it's good practice to

wilcox.test(pre_1980, post_1980)

# ================================================
# STEP 5: CORRELATION ANALYSIS
# ================================================

# --- 5a. Visualize the relationship first ---
plot(combined$CO2, combined$Temp_Anomaly,
     main = "Temperature Anomaly vs CO2 Emissions",
     xlab = "CO2 (million tonnes)",
     ylab = "Temperature anomaly (°C)",
     pch = 19, col = "steelblue")

# Add a trend line to see the shape of the relationship
abline(lm(Temp_Anomaly ~ CO2, data = combined), col = "red", lwd = 2)

# --- 5b. Pearson correlation test ---
cor.test(combined$CO2, combined$Temp_Anomaly, method = "pearson")
# H0: true correlation is 0 (no linear relationship)
# H1: true correlation is not 0

# --- 5c. (Optional but good practice) Spearman's rank correlation ---
cor.test(combined$CO2, combined$Temp_Anomaly, method = "spearman")

# ================================================
# STEP 6: LINEAR REGRESSION
# ================================================

# --- 6a. Fit the model ---
model1 <- lm(Temp_Anomaly ~ CO2, data = combined)
summary(model1)

# --- 6b. Confidence intervals for the coefficients ---
confint(model1)

# --- 6c. RESIDUAL DIAGNOSTICS ---

# i. Normality of residuals
shapiro.test(model1$residuals)

par(mfrow = c(1, 2))
qqnorm(model1$residuals, main = "Q-Q Plot: Model Residuals")
qqline(model1$residuals, col = "red")

hist(model1$residuals, main = "Histogram of Residuals",
     xlab = "Residuals", col = "steelblue", breaks = 15)
par(mfrow = c(1, 1))

# ii. Homoscedasticity (equal variance) - residuals vs fitted values
plot(model1$fitted.values, model1$residuals,
     main = "Residuals vs Fitted Values",
     xlab = "Fitted values", ylab = "Residuals",
     pch = 19, col = "steelblue")
abline(h = 0, col = "red", lwd = 2)

# --- 6d. Full diagnostic panel (R's built-in 4-plot view) ---
par(mfrow = c(2, 2))
plot(model1)
par(mfrow = c(1, 1))

