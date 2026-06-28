# =========================
# SimulaÃ§Ã£o do modelo de cÃ³lera + anÃ¡lises de sensibilidade
# =========================

library(deSolve)
library(ggplot2)
library(tidyr)
library(dplyr)

# -------------------------
# 1. DefiniÃ§Ã£o do modelo
# -------------------------
cholera_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # PopulaÃ§Ã£o humana total
    N <- S1 + S2 + I1 + I2 + R
    
    # Evitar divisÃ£o por zero
    if (N <= 0) N <- 1
    
    # ForÃ§as de infeÃ§Ã£o
    lambda1_env <- beta1 * B / (B + K)
    lambda2_env <- sigma * beta1 * B / (B + K)
    
    lambda1_dir <- beta2 * (I1 + I2) / N
    lambda2_dir <- sigma * beta2 * (I1 + I2) / N
    
    # EquaÃ§Ãµes diferenciais
    dS1 <- alpha * Lambda -
      lambda1_env * S1 -
      lambda1_dir * S1 -
      mu * S1
    
    dS2 <- (1 - alpha) * Lambda -
      lambda2_env * S2 -
      lambda2_dir * S2 -
      mu * S2
    
    dI1 <- lambda1_env * S1 +
      lambda1_dir * S1 -
      tau1 * I1 -
      (mu + muc) * I1
    
    dI2 <- lambda2_env * S2 +
      lambda2_dir * S2 -
      tau2 * I2 -
      (mu + muc) * I2
    
    dR <- tau1 * I1 + tau2 * I2 - mu * R
    
    dB <- phi1 * I1 + phi2 * I2 + (bB - muB) * B
    
    list(c(dS1, dS2, dI1, dI2, dR, dB))
  })
}

# -------------------------
# 2. FunÃ§Ã£o auxiliar para correr o modelo
# -------------------------
run_model <- function(parms, init, times) {
  out <- ode(
    y = init,
    times = times,
    func = cholera_model,
    parms = parms,
    method = "lsoda"
  )
  
  out <- as.data.frame(out)
  
  out %>%
    mutate(
      N = S1 + S2 + I1 + I2 + R,
      I_total = I1 + I2
    )
}

# -------------------------
# 3. ParÃ¢metros de base
# -------------------------

S_total0 <- 10000
I10 <- 50
I20 <- 25
R0  <- 0
B0  <- 3000

params <- c(
  mu     = 1/(64*365),
  Lambda = NA,
  alpha  = 0.70,
  sigma  = 0.50,
  beta1  = 0.077,
  beta2  = 0.003,
  K      = 1e4,
  phi1   = 1.00,
  phi2   = 0.60,
  muB    = 0.12,
  bB     = 0.03,
  tau1   = 1/7,
  tau2   = 1/14,
  muc    = 0.0025
)

# -------------------------
# 4. CondiÃ§Ãµes iniciais coerentes com alpha
# -------------------------
alpha0 <- unname(params["alpha"])
mu0 <- unname(params["mu"])

init <- c(
  S1 = alpha0 * S_total0,
  S2 = (1 - alpha0) * S_total0,
  I1 = I10,
  I2 = I20,
  R  = R0,
  B  = B0
)

N0 <- unname(init["S1"] + init["S2"] + init["I1"] + init["I2"] + init["R"])
params["Lambda"] <- mu0 * N0

# -------------------------
# 5. Tempo de simulaÃ§Ã£o
# -------------------------
times <- seq(0, 200, by = 1)

# -------------------------
# 6. SimulaÃ§Ã£o base
# -------------------------
out <- run_model(params, init, times)

# -------------------------
# 7. GrÃ¡fico geral
# -------------------------
out_long <- out %>%
  select(time, S1, S2, I1, I2, R, B, I_total) %>%
  pivot_longer(
    cols = -time,
    names_to = "compartment",
    values_to = "value"
  )

ggplot(out_long, aes(x = time, y = value, color = compartment)) +
  geom_line(linewidth = 1) +
  labs(
    title = "SimulaÃ§Ã£o corrigida do modelo de cÃ³lera",
    x = "Tempo (dias)",
    y = "Valores",
    color = "Compartimento"
  ) +
  theme_classic(base_size = 13)

# -------------------------
# 8. GrÃ¡fico dos infetados
# -------------------------
ggplot(out, aes(x = time)) +
  geom_line(aes(y = I1, color = "I1"), linewidth = 1) +
  geom_line(aes(y = I2, color = "I2"), linewidth = 1) +
  geom_line(aes(y = I_total, color = "I_total"), linewidth = 1.1) +
  labs(
    title = "Dinamica dos infetados",
    x = "Tempo (dias)",
    y = "Numero de individuos",
    color = ""
  ) +
  theme_classic(base_size = 13)

# -------------------------
# 9. GrÃ¡fico do ambiente
# -------------------------
ggplot(out, aes(x = time, y = B)) +
  geom_line(linewidth = 1) +
  labs(
    title = "DinÃ¢mica do patÃ³geno no ambiente",
    x = "Tempo (dias)",
    y = "B"
  ) +
  theme_classic(base_size = 13)

# -------------------------
# 10. GrÃ¡fico dos compartimentos humanos
# -------------------------
out_human <- out %>%
  select(time, S1, S2, I1, I2, R) %>%
  pivot_longer(
    cols = -time,
    names_to = "compartmento",
    values_to = "value"
  )

ggplot(out_human, aes(x = time, y = value, color = compartment)) +
  geom_line(linewidth = 1) +
  labs(
    title = "Dinamica dos compartimentos humanos",
    x = "Tempo (dias)",
    y = "Numero de individuos",
    color = "Compartimento"
  ) +
  theme_classic(base_size = 13)

# =========================================================
# ANÃLISE 1: efeito de muB
# =========================================================
expression(mu_B)values<- c(0.08, 0.12, 0.18)

scenario_muB <- lapply(muB_values, function(x) {
  p <- params
  p["muB"] <- x
  
  run_model(p, init, times) %>%
    mutate(muB_scenario = paste0("muB = ", x))
}) %>%
  bind_rows()

ggplot(scenario_muB, aes(x = time, y = B, color = muB_scenario)) +
  geom_line(linewidth = 1) +
  labs(
    x = "Tempo (dias)",
    y = expression(B),
    color = ""
  ) +
  theme_classic(base_size = 13)

# =========================================================
# ANÃLISE 2: efeito de sigma
# =========================================================
sigma_values<- c(0.30, 0.50, 0.70)

scenario_ sigma<- lapply(sigma_values, function(x) {
  p <- params
  p["sigma"] <- x
  
  run_model(p, init, times) %>%
    mutate(sigma_scenario = paste0("sigma = ", x))
}) %>%
  bind_rows()

ggplot(scenario_sigma, aes(x = time, y = I_total, color = sigma_scenario)) +
  geom_line(linewidth = 1) +
  labs(
    x = "Tempo (dias)",
    y = "I_total",
    color = ""
  ) +
  theme_classic(base_size = 13)

ggplot(scenario_sigma, aes(x = time, y = I1, color = sigma_scenario)) +
  geom_line(linewidth = 1) +
  labs(

    x = "Tempo (dias)",
    y = "I_1",
    color = ""
  ) +
  theme_classic(base_size = 13)

ggplot(scenario_sigma, aes(x = time, y = I2, color = sigma_scenario)) +
  geom_line(linewidth = 1) +
  labs(
    x = "Tempo (dias)",
    y = "I_2",
    color = ""
  ) +
  theme_classic(base_size = 13)

# =========================================================
# ANÃLISE 3: efeito de beta1
# =========================================================
beta1_values <- c(0.05, 0.077, 0.10)

scenario_beta1 <- lapply(beta1_values, function(x) {
  p <- params
  p["beta1"] <- x
  
  run_model(p, init, times) %>%
    mutate(beta1_scenario = paste0("beta1 = ", x))
}) %>%
  bind_rows()

ggplot(scenario_beta1, aes(x = time, y = B, color = beta1_scenario)) +
  geom_line(linewidth = 1) +
  labs(
    x = "Tempo (dias)",
    y = expression(B),
    color = ""
  ) +
  theme_classic(base_size = 13)

ggplot(scenario_beta1, aes(x = time, y = I_total, color = beta1_scenario)) +
  geom_line(linewidth = 1) +
  labs(
  
    x = "Tempo (dias)",
    y = expression(I_total),
    color = ""
  ) +
  theme_classic(base_size = 13)

# =========================================================
# ANÃLISE 4: efeito de alpha
# =========================================================
alpha_values <- c(0.30, 0.50, 0.70, 1)

scenario_alpha <- lapply(alpha_values, function(x) {
  p <- params
  p["alpha"] <- x
  
  init_alpha <- c(
    S1 = x * S_total0,
    S2 = (1 - x) * S_total0,
    I1 = I10,
    I2 = I20,
    R  = R0,
    B  = B0
  )
  
  N0_alpha <- unname(init_alpha["S1"] + init_alpha["S2"] + init_alpha["I1"] + init_alpha["I2"] + init_alpha["R"])
  p["Lambda"] <- unname(p["mu"]) * N0_alpha
  
  run_model(p, init_alpha, times) %>%
    mutate(alpha_scenario = paste0("alpha = ", x))
}) %>%
  bind_rows()

ggplot(scenario_alpha, aes(x = time, y = I_total, color = alpha_scenario)) +
  geom_line(linewidth = 1) +
  labs(
    x = "Tempo (dias)",
    y = expression(I_total),
    color = ""
  ) +
  theme_classic(base_size = 13)

ggplot(scenario_alpha, aes(x = time, y = I1, color = alpha_scenario)) +
  geom_line(linewidth = 1) +
  labs(
    x = "Tempo (dias)",
    y = expression(I_1),
    color = ""
  ) +
  theme_classic(base_size = 13)

ggplot(scenario_alpha, aes(x = time, y = I2, color = alpha_scenario)) +
  geom_line(linewidth = 1) +
  labs(
    x = "Tempo (dias)",
    y = expression(I_2),
    color = ""
  ) +
  theme_classic(base_size = 13)

ggplot(scenario_alpha, aes(x = time, y = B, color = alpha_scenario)) +
  geom_line(linewidth = 1) +
  labs(
    x = "Tempo (dias)",
    y = expression(B),
    color = ""
  ) +
  theme_classic(base_size = 13)


# =========================================================
# ANÃLISE 6: mapa de calor (alpha vs sigma)
# =========================================================

alpha_grid <- seq(0.3, 0.9, length.out = 20)
sigma_grid <- seq(0.3, 0.9, length.out = 20)

results_as <- expand.grid(alpha = alpha_grid, sigma = sigma_grid)

compute_peak_I2 <- function(alpha_val, sigma_val) {
  p <- params
  p["alpha"] <- alpha_val
  p["sigma"] <- sigma_val
  
  init_temp <- c(
    S1 = alpha_val * S_total0,
    S2 = (1 - alpha_val) * S_total0,
    I1 = I10,
    I2 = I20,
    R  = R0,
    B  = B0
  )
  
  N0_temp <- sum(init_temp[1:5])
  p["Lambda"] <- p["mu"] * N0_temp
  
  out_temp <- run_model(p, init_temp, times)
  
  return(max(out_temp$I2))
}

results_as$peak_I2 <- mapply(
  compute_peak_I2,
  results_as$alpha,
  results_as$sigma
)

ggplot(results_as, aes(x = alpha, y = sigma, fill = peak_I2)) +
  geom_tile() +
  scale_fill_viridis_c(option = "inferno") +
  labs(

    x = expression (alpha),
    y = expression (sigma),
    fill = "Pico de I2"
  ) +
  theme_classic(base_size = 13)


# =========================================================
# ANÃLISE 7: heatmap beta1 vs muB usando peak(I_total)
# =========================================================

beta1_grid <- seq(0.04, 0.12, length.out = 20)
muB_grid   <- seq(0.06, 0.20, length.out = 20)

results_bm <- expand.grid(beta1 = beta1_grid, muB = muB_grid)

compute_peak_I_total <- function(beta1_val, muB_val) {
  p <- params
  p["beta1"] <- beta1_val
  p["muB"]   <- muB_val
  
  out_temp <- run_model(p, init, times)
  
  return(max(out_temp$I_total))
}

results_bm$peak_I_total <- mapply(
  compute_peak_I_total,
  results_bm$beta1,
  results_bm$muB
)

ggplot(results_bm, aes(x = beta1, y = muB, fill = peak_I_total)) +
  geom_tile() +
  scale_fill_viridis_c(option = "inferno") +
  labs(
    title = "Peak total infected across beta1 and muB",
    x = expression(beta[1] ~ "(environmental transmission rate)"),
    y = expression(mu[B] ~ "(environmental decay rate)"),
    fill = "Pico de I_total"
  ) +
  theme_classic(base_size = 13)


ggplot(results_bm, aes(x = beta1, y = muB, fill = peak_I_total)) +
  geom_tile() +
  geom_contour(aes(z = peak_I_total), color = "white", alpha = 0.6) +
  scale_fill_viridis_c(option = "inferno") +
  labs(
    x = expression(beta[1]),
    y = expression(mu[B]),
    fill = "Pico de I_total"
  ) +
  theme_classic(base_size = 13)


# =========================================================
# ANÃLISE 8: heatmap ProporÃ§Ã£o vulnerÃ¡vel
# =========================================================
alpha_grid <- seq(0.3, 0.9, length.out = 20)
sigma_grid <- seq(0.3, 0.9, length.out = 20)

results_as <- expand.grid(alpha = alpha_grid, sigma = sigma_grid)

compute_prop_vulnerable_peaktotal <- function(alpha_val, sigma_val) {
  p <- params
  p["alpha"] <- alpha_val
  p["sigma"] <- sigma_val
  
  init_temp <- c(
    S1 = alpha_val * S_total0,
    S2 = (1 - alpha_val) * S_total0,
    I1 = I10,
    I2 = I20,
    R  = R0,
    B  = B0
  )
  
  N0_temp <- sum(init_temp[1:5])
  p["Lambda"] <- p["mu"] * N0_temp
  
  out_temp <- run_model(p, init_temp, times)
  
  idx_peak_total <- which.max(out_temp$I1 + out_temp$I2)
  
  I1_at_peak_total <- out_temp$I1[idx_peak_total]
  I2_at_peak_total <- out_temp$I2[idx_peak_total]
  
  prop_vulnerable <- I1_at_peak_total / (I1_at_peak_total + I2_at_peak_total)
  
  return(prop_vulnerable)
}

results_as$prop_vulnerable <- mapply(
  compute_prop_vulnerable_peaktotal,
  results_as$alpha,
  results_as$sigma
)

ggplot(results_as, aes(x = alpha, y = sigma, fill = prop_vulnerable)) +
  geom_tile() +
  scale_fill_viridis_c(
    option = "inferno",
    limits = c(0, 1)
  ) +
  labs(
    x = expression(alpha),
    y = expression(sigma),
    fill = "Proporção vulneravel"
  ) +
  theme_classic(base_size = 13)

