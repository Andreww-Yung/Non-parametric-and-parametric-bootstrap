data <- read.csv("QC.csv")
r <- 1.6
alpha_hat <- (mean(data$Tday^r)^(1/r))
alpha_hat

B <- 100000
g_boot <- numeric(B)

set.seed(123)

for (i in 1:B){
  T_star <- rweibull(n = 60, shape = r, scale = alpha_hat)
  alpha_star <- mean(T_star^r)^(1/r)
  g_boot[i] <- alpha_star * (-log(1-0.2))^(5/8)
}

hist(g_boot,      
     main = "Parametric Bootstrap Distribution of g",
     xlab = "Bootstrap estimates of g"
)

mean(g_boot)
quantile(g_boot, c(0.025, 0.975))

####################################
######### Non-Parametric ###########
####################################


g_hat <- quantile(data$Tday, 0.20)

g_boot <- numeric(B)

for (i in 1:B) {
  T_star <- sample(data$Tday, size = 60, replace = TRUE)
  g_boot[i] <- quantile(T_star, 0.20)
}


hist(g_boot,
     main = "Nonparametric Bootstrap Distribution of g",
     xlab = "Bootstrap estimates of g"
)

mean(g_boot)


B <- 1000
K <- 1000
boot_se <- function(data, K = 1000) {
  
  n <- length(data)
  
  estimates <- replicate(K, {
    sample_star <- sample(data, n, replace = TRUE)
    quantile(sample_star, 0.20)
  })
  
  sd(estimates)
}

se_hat <- boot_se(data$Tday, 1000)
t_star <- numeric(B)

for (i in 1:B) {
  T_star <- sample(data$Tday, 60, replace = TRUE)
  g_star <- quantile(T_star, 0.20)
  se_star <- boot_se(T_star)
  t_star[i] <- (g_star - g_hat) / se_star
}

t_quantiles <- quantile(t_star, c(0.025, 0.975))

CI_lower <- g_hat - t_quantiles[2] * se_hat
CI_upper <- g_hat - t_quantiles[1] * se_hat

c(CI_lower, CI_upper)

