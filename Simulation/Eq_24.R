library(dplyr)
library(tidyr)
library(ggplot2)

# Toy model setups
ages <- 0:3; n_min <- 1; n_max <- 2; Q <- 14; T_max <- 25; alpha1 <- 0.5
# Suvival probs
u <- array(0, dim = c(4, T_max, 2))
for (tau in 1:T_max) {
  trend <- (tau - 1) / (T_max - 1)
  u[1, tau, 1] <- 0.70 + 0.15 * trend; u[2, tau, 1] <- 0.75 + 0.15 * trend
  u[3, tau, 1] <- 0.65 + 0.15 * trend; u[1, tau, 2] <- 0.65 + 0.15 * trend
  u[2, tau, 2] <- 0.70 + 0.15 * trend; u[3, tau, 2] <- 0.60 + 0.15 * trend
}
# Fert rates
f_rate <- array(0, dim = c(4, T_max, 2))
for (tau in 1:T_max) {
  cyc <- 1 + 0.25 * sin(2 * pi * tau / 12)
  f_rate[2, tau, 1] <- 0.85 * cyc; f_rate[3, tau, 1] <- 0.95 * cyc
  f_rate[2, tau, 2] <- 0.80 * cyc; f_rate[3, tau, 2] <- 0.90 * cyc
}
# single contribution pmf
get_psi <- function(x, tau, gp, go) {
  if (x < n_min || x > n_max || tau < 1 || tau > T_max) {
    v <- rep(0, Q + 1); v[1] <- 1;
    return(v)
  }
  sex_mult <- ifelse(go == 1, alpha1, 1 - alpha1)
  lam <- f_rate[x + 1, tau, gp] * sex_mult
  p <- dpois(0:Q, lambda = lam)
  p / sum(p)
}
# convolution (trun at Q)
conv_trunc <- function(a, b) {
  convv <- convolve(a, rev(b), type = "open")[1:(Q + 1)]
  convv[convv < 0] <- 0
  s <- sum(convv)
  if (s == 0) return(convv)
  convv / s
}
# power conv
conv_power <- function(pmf, m) {
  convv <- rep(0, Q + 1); convv[1] <- 1
  if (m == 0) {return(convv)}
  for (k in seq_len(m)) {convv <- conv_trunc(convv, pmf)}
  return(convv)
}
# mathbb U acts on pmf and survives them
build_U <- function(s_prime, s, tau, gamma) {
  M <- matrix(0, nrow = Q + 1, ncol = Q + 1)
  if (s <= s_prime) {
    diag(M) <- 1
    return(M)
  }
  surv_prob <- 1
  for (a in s_prime:(s - 1)) {
    surv_prob <- surv_prob * u[a + 1, tau + (a - s_prime), gamma]
  }
  for (j in 0:Q) {
    M[1:(j + 1), j + 1] <- dbinom(0:j, size = j, prob = surv_prob)
  }
  return(M)
}
# single contribution pmf
phi_single <- function(r, g, Sigma, gamma_r, s_r, go, t) {
  # Death-age pmf p_{d_r}^{gamma_r}(t - s_r) for d_r in 0..3
  p_alive_age <- numeric(4); p_alive_age[1] <- 1
  for (k in 1:3) { p_alive_age[k +1] <- p_alive_age[k]* u[k,t -s_r + (k - 1), gamma_r] }
  p_death_age <- c(p_alive_age[1]-p_alive_age[2],p_alive_age[2]-p_alive_age[3],p_alive_age[3]-p_alive_age[4],p_alive_age[4])
  # Base case i = g - 1
  if (r == g - 1) {
    S_g <- seq(s_r - n_max, s_r - n_min); S_g <- S_g[S_g %in% Sigma]
    if (length(S_g) == 0) {
      e1 <- rep(0, Q + 1); e1[1] <- 1;
      return(e1)
    }
    age_pmfs <- list()
    for (s_g in S_g) {
      x <- s_r - s_g
      psi <- get_psi(x, t - s_g, gamma_r, go)
      age_pmfs[[as.character(s_g)]] <- as.vector(build_U(0, s_g, t - s_g, go) %*% psi)
    }
    phi_out <- rep(0, Q + 1)
    for (d in 0:3) {
      if (p_death_age[d + 1] <= 0) next
      path_pmf <- rep(0, Q + 1); path_pmf[1] <- 1
      for (s_g in S_g) {
        x <- s_r - s_g
        if (x <= d) {
          path_pmf <- conv_trunc(path_pmf, age_pmfs[[as.character(s_g)]])
        }
      }
      phi_out <- phi_out + p_death_age[d + 1] * path_pmf
    }
    return(phi_out / sum(phi_out))
  }
  # Recursive r < g - 1
  S_next <- seq(s_r - n_max, s_r - n_min); S_next <- S_next[S_next >= 0 & S_next <= 3]
  omega_list <- list()
  for (s_next in S_next) {
    x <- s_r - s_next
    for (g_next in 1:2) {
      psi <- get_psi(x, t - s_next, gamma_r, g_next)
      phi_child <- phi_single(r + 1, g, Sigma, g_next, s_next, go, t)
      nu <- rep(0, Q + 1)
      for (m in 0:Q) {
        if (psi[m + 1] > 0) {
          nu <- nu + psi[m + 1] * conv_power(phi_child, m)
        }
      }
      omega_list[[paste(s_next, g_next, sep = "_")]] <- nu
    }
  }
  phi_out <- rep(0, Q + 1)
  for (d in 0:3) {
    if (p_death_age[d + 1] <= 0) next
    path_pmf <- rep(0, Q + 1); path_pmf[1] <- 1
    for (s_next in S_next) {
      x <- s_r - s_next
      if (x <= d) {
        for (g_next in 1:2) {
          path_pmf <- conv_trunc(path_pmf, omega_list[[paste(s_next, g_next, sep = "_")]])
        }
      }
    }
    phi_out <- phi_out + p_death_age[d + 1] * path_pmf
  }
  return(phi_out / sum(phi_out))
}
## Operator kin formula
kin_YS_func <- function(S1_O, g, Sigma, t, I_O_family) {
  out <- rep(0, 2 * (Q + 1))
  for (go in 1:2) {
    pmf_go <- rep(0, Q + 1); pmf_go[1] <- 1
    for (s1 in S1_O) {
      i_block <- I_O_family[[as.character(s1)]]
      for (g1 in 1:2) {
        i_g1 <- i_block[((g1 - 1) * (Q + 1) + 1):(g1 * (Q + 1))]
        phi_1 <- phi_single(r = 1, g = g, Sigma = Sigma, gamma_r = g1, s_r = s1, go = go, t = t)
        G_mat <- matrix(0, nrow = Q + 1, ncol = Q + 1)
        for (j in 0:Q) G_mat[, j + 1] <- conv_power(phi_1, j)
        pmf_go <- conv_trunc(pmf_go, as.vector(G_mat %*% i_g1))
      }
    }
    out[((go - 1) * (Q + 1) + 1):(go * (Q + 1))] <- pmf_go
  }
  out
}

# Evaluate Eq (23) & Eq (27) for s3 in {0, 1, 2} and jointly over Sigma = {0, 1, 2}
t_obs <- 16
# Eq (26): I_a^O = {tilde{psi}_{beta_1 - s1, t - s1}} for s1 in S1^O = {3}
I_sib <- list("3" = c(get_psi(1, 13, gp = 1, go = 1), get_psi(1, 13, gp = 1, go = 2)))

s3_ages <- 0:2
kin_YS_func_list <- lapply(s3_ages, function(s3) {kin_YS_func(S1_O = 3, g = 3, Sigma = s3, t = t_obs, I_O_family = I_sib)[1:(Q + 1)]})
names(kin_YS_func_list) <- as.character(s3_ages)

kin_YS_func_Sigma <- kin_YS_func(S1_O = 3, g = 3, Sigma = 0:2, t = t_obs, I_O_family = I_sib)[1:(Q + 1)]

#Micro-simulation
set.seed(2)
N_sim <- 500000
mc_gn_mat <- matrix(0L, nrow = N_sim, ncol = length(s3_ages))
colnames(mc_gn_mat) <- paste0("s3_", s3_ages)
for (sim in seq_len(N_sim)) {
  n_sis <- rpois(1, f_rate[2, 13, 1] * alpha1)
  n_bro <- rpois(1, f_rate[2, 13, 1] * (1 - alpha1))

  nieces_born_14  <- 0L
  nephews_born_14 <- 0L
  nieces_born_15  <- 0L
  nephews_born_15 <- 0L

  for (gp in 1:2) {
    n_sib <- if (gp == 1) n_sis else n_bro
    if (n_sib > 0) {
      n_alive_1 <- rbinom(1, n_sib, u[1, 13, gp])
      if (n_alive_1 > 0) {
        nieces_born_14  <- nieces_born_14  + rpois(1, n_alive_1 * f_rate[2, 14, gp] * alpha1)
        nephews_born_14 <- nephews_born_14 + rpois(1, n_alive_1 * f_rate[2, 14, gp] * (1 - alpha1))

        n_alive_2 <- rbinom(1, n_alive_1, u[2, 14, gp])
        if (n_alive_2 > 0) {
          nieces_born_15  <- nieces_born_15  + rpois(1, n_alive_2 * f_rate[3, 15, gp] * alpha1)
          nephews_born_15 <- nephews_born_15 + rpois(1, n_alive_2 * f_rate[3, 15, gp] * (1 - alpha1))
        }
      }
    }
  }

  gn0 <- 0L
  gn1_born <- 0L

  # Cohort born at tau = 14: survive to age 1 (tau = 15), reproduce, then survivors reach age 2 (tau = 16)
  if (nieces_born_14 > 0) {
    n14_f_age1 <- rbinom(1, nieces_born_14, u[1, 14, 1])
    if (n14_f_age1 > 0) {
      gn1_born <- gn1_born + rpois(1, n14_f_age1 * f_rate[2, 15, 1] * alpha1)
      n14_f_age2 <- rbinom(1, n14_f_age1, u[2, 15, 1])
      if (n14_f_age2 > 0) gn0 <- gn0 + rpois(1, n14_f_age2 * f_rate[3, 16, 1] * alpha1)
    }
  }
  if (nephews_born_14 > 0) {
    n14_m_age1 <- rbinom(1, nephews_born_14, u[1, 14, 2])
    if (n14_m_age1 > 0) {
      gn1_born <- gn1_born + rpois(1, n14_m_age1 * f_rate[2, 15, 2] * alpha1)
      n14_m_age2 <- rbinom(1, n14_m_age1, u[2, 15, 2])
      if (n14_m_age2 > 0) gn0 <- gn0 + rpois(1, n14_m_age2 * f_rate[3, 16, 2] * alpha1)
    }
  }

  # Cohort born at tau = 15: survive to age 1 (tau = 16) and produce s3 = 0 great-nieces
  if (nieces_born_15 > 0) {
    n15_f_surv <- rbinom(1, nieces_born_15, u[1, 15, 1])
    if (n15_f_surv > 0) gn0 <- gn0 + rpois(1, n15_f_surv * f_rate[2, 16, 1] * alpha1)
  }
  if (nephews_born_15 > 0) {
    n15_m_surv <- rbinom(1, nephews_born_15, u[1, 15, 2])
    if (n15_m_surv > 0) gn0 <- gn0 + rpois(1, n15_m_surv * f_rate[2, 16, 2] * alpha1)
  }

  # Great-nieces born at tau = 15 must survive 1 year (age 0 -> 1 at tau = 15) to be alive at t = 16
  gn1 <- if (gn1_born > 0) rbinom(1, gn1_born, u[1, 15, 1]) else 0L
  gn2 <- 0L

  mc_gn_mat[sim, ] <- c(gn0, gn1, gn2)
}
mc_pmf_by_s3 <- lapply(seq_along(s3_ages), function(idx) {tabulate(pmin(mc_gn_mat[, idx], Q) + 1, nbins = Q + 1) / N_sim})
names(mc_pmf_by_s3) <- as.character(s3_ages)
mc_pmf_Sigma <- tabulate(pmin(rowSums(mc_gn_mat), Q) + 1, nbins = Q + 1) / N_sim

df_gn_all <- bind_rows(lapply(as.character(s3_ages), function(s_lbl) {tibble(age_group  = paste0("s3 = ", s_lbl),
                                                                             number_kin = 0:Q,
                                                                             pmf= kin_YS_func_list[[s_lbl]],
                                                                             simulation = mc_pmf_by_s3[[s_lbl]])}),
                       tibble(age_group= "Sigma = {0, 1, 2}",
                              number_kin = 0:Q,
                              pmf= kin_YS_func_Sigma,
                              simulation = mc_pmf_Sigma))

df_gn_long <- df_gn_all %>%
  pivot_longer(cols = c(pmf, simulation), names_to = "method", values_to = "prob")

fig_ <- ggplot(df_gn_long %>% filter(number_kin < 7), aes(x = number_kin, y = prob, fill = method)) +
  geom_col(position = "dodge") +
  facet_wrap(~ age_group) +
  labs(x = "Number of great-nieces", y = "Probability") +
  theme_bw() +
  scale_color_manual(labels = c("Microsimulation","PMF model"), values = c("black","orange"))+
  scale_fill_manual(labels = c("Microsimulation","PMF model"), values = c("black","orange")) +
  theme(legend.position = "top")
ggsave("Results/Figures/Toy_gNN.png", fig_, width = 10, height = 6)
df_gn_all %>%
  group_by(age_group) %>%
  summarise(max_err = max(abs(pmf - simulation)),
            l1_err  = sum(abs(pmf - simulation)),
            .groups = "drop")
