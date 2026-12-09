library(readr)
library(ggplot2)
library(dplyr)
mv1 <- readr::read_rds("data/female_mort_vecs_1922_2070.Rds")
mv2 <- readr::read_rds("data/male_mort_vecs_1922_2070.Rds")
fv1 <- readr::read_rds("data/female_fert_vecs_1938_2070.Rds")
fv2 <- readr::read_rds("data/male_fert_vecs_1938_2070.Rds")
mort_start <- which(sapply(1:length(mv1), function(x){mv1[[x]]$year}) == fv1[[1]]$year)
mort_female_1938_2070 <- mv1[mort_start:length(mv1)]
mort_male_1938_2070 <- mv2[mort_start:length(mv2)]
fert_female_1938_2070 <- fv1
fert_male_1938_2070 <- fv2
mother_fertile_range_max <- which(fert_female_1938_2070[[1]][["f_vec"]]>0) %>% length()

####################### Aunts anc uncels
f_age <- 50
auncs_df <- data.frame()
for(cohort in c("1980" , "2000" , "2020")){
  year_ch <- as.character( as.numeric(cohort) + f_age )
  probss <- auncles_PMF_optimised_IND(f_age, (f_age-30):(100),
                                   mort_female_1938_2070,
                                   mort_male_1938_2070,
                                   fert_female_1938_2070,
                                   fert_male_1938_2070,
                                   10,
                                   0.51,
                                   year_ch)
  temp <- data.frame(numbers = seq(0, 9),
                     prob_aunt = probss[1:10],
                     prob_unc = probss[11:20],
                     age_focal = 50,
                     period = year_ch)
  auncs_df <- rbind(auncs_df, temp)
}


auncs_df %>% head()
#saveRDS(auncs_df, "Results/Auncs_F_50_coh_1980_2020_IND.Rds")
#auncs_df <- readr::read_rds("Results/Auncs_F_50_coh_1980_2020_IND.Rds")
auncs_df_long <- auncs_df %>% reshape2::melt(id = c("numbers" , "age_focal" , "period")) %>%
  transmute(numbers = numbers, age_focal = age_focal, Year = period, Sex = variable, prob = value)
stat_df <- auncs_df_long %>%
  dplyr::group_by(Sex, Year) %>%
  dplyr::summarise(
    expectation = sum(numbers * prob),
    s2 = sum(numbers^2 * prob),
    s3 = sum(numbers^3 * prob),
    variance = pmax(0, s2 - expectation^2),
    sd = sqrt(variance),
    m3 = s3 + 2 * expectation^3 - 3 * expectation * s2,
    skew = dplyr::if_else(variance > .Machine$double.eps, m3 / (variance^1.5), 0),
    .groups = "drop"
  )
to_add <- stat_df %>% dplyr::select(Sex, Year, expectation, variance, skew)
max_prob <- max(auncs_df_long$prob)
max_numbers <- max(auncs_df_long$numbers)
to_add_labels <- to_add %>% group_by(Sex, Year) %>%
  summarise(
    label = paste0(
      "Mean: ", format(round(expectation[1], 2), nsmall = 2), "\n",
      "Var: ", format(round(variance[1], 2), nsmall = 2), "\n",
      "Skew: ", format(round(skew[1], 2), nsmall = 2)
    )
  ) %>%
  mutate(
    x_pos = max_numbers - 0.5,
    y_pos = max_prob * (1 - 0.2 * (row_number() - 1))
  ) %>%
  ungroup()
labeN <- c("prob_aunt" = "Aunts",
           "prob_unc" = "Uncles")
auncs_plt <- auncs_df_long %>%
  ggplot(aes(x = numbers, y = prob, color = Year, fill = Year)) +
  facet_wrap(~Sex, labeller = as_labeller(labeN)) +
  geom_bar(position = "dodge", stat = "identity")+
  theme_bw() +
  geom_text(
    data = to_add_labels,
    aes(x = x_pos, y = y_pos, label = label, color = Year),
    vjust = 1,
    hjust = 1,
    size = 3.5,
    fontface = "plain",
    lineheight = 0.9,
    inherit.aes = FALSE
  ) + theme(legend.position = "top") +
    geom_text(
    data = to_add_labels,
    aes(x = x_pos, y = y_pos + 0.015, label = paste("Year", Year), color = Year),
    vjust = 1,
    hjust = 1,
    size = 4,
    fontface = "bold",
    inherit.aes = FALSE
  ) +
  scale_x_binned(n.breaks = max_numbers + 1, show.limits = TRUE) +
  labs(x = "Numbers",
    y = "Probability"
  ) +
  theme(legend.position = "top",
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        text = element_text(size = 12))
auncs_plt
#ggsave(paste0(fig_path, "/Auncs_C.png"), auncs_plt, width = 10, height = 6)

##################### NIeces and nephews ###################
f_age <- 50
nibs_df <- data.frame()
for(cohort in c("1980" , "2000" , "2020")){
  year_ch <- as.character( as.numeric(cohort) + f_age )
  probss <- nibs_PMF_optimised_IND(f_age, 0:f_age,
                               mort_female_1938_2070,
                               mort_male_1938_2070,
                               fert_female_1938_2070,
                               fert_male_1938_2070,
                               10,
                               0.51,
                               year_ch)
  probss <- probss[,1]
  temp <- data.frame(numbers = seq(0, 9),
                     prob_niece = probss[1:10],
                     prob_neph = probss[11:20],
                     age_focal = 50,
                     period = year_ch)
  nibs_df <- rbind(nibs_df, temp)
}
nibs_df %>% head()
#saveRDS(nibs_df, "Results/Nibs_F_50_coh_1980_2020_IND.Rds")
#nibs_df <- readr::read_rds("Results/Nibs_F_50_coh_1980_2020_IND.Rds")
nibs_df_long <- nibs_df %>% reshape2::melt(id = c("numbers" , "age_focal" , "period")) %>%
  transmute(numbers = numbers, age_focal = age_focal, Year = period, Sex = variable, prob = value)
stat_df <- nibs_df_long %>%
  dplyr::group_by(Sex, Year) %>%
  dplyr::summarise(
    expectation = sum(numbers * prob),
    s2 = sum(numbers^2 * prob),
    s3 = sum(numbers^3 * prob),
    variance = pmax(0, s2 - expectation^2),
    sd = sqrt(variance),
    m3 = s3 + 2 * expectation^3 - 3 * expectation * s2,
    skew = dplyr::if_else(variance > .Machine$double.eps, m3 / (variance^1.5), 0),
    .groups = "drop"
  )
to_add <- stat_df %>% dplyr::select(Sex, Year, expectation, variance, skew)
max_prob <- max(nibs_df_long$prob)
max_numbers <- max(nibs_df_long$numbers)
to_add_labels <- to_add %>% group_by(Sex, Year) %>%
  summarise(
    label = paste0(
      "Mean: ", format(round(expectation[1], 2), nsmall = 2), "\n",
      "Var: ", format(round(variance[1], 2), nsmall = 2), "\n",
      "Skew: ", format(round(skew[1], 2), nsmall = 2)
    )
  ) %>%
  mutate(
    x_pos = max_numbers - 0.5,
    y_pos = max_prob * (1 - 0.2 * (row_number() - 1))
  ) %>%
  ungroup()
labeN <- c("prob_niece" = "Nieces",
           "prob_neph" = "Nephews")
nibs_plt <- nibs_df_long %>%
  ggplot(aes(x = numbers, y = prob, color = Year, fill = Year)) +
  facet_wrap(~Sex, labeller = as_labeller(labeN)) +
  geom_bar(position = "dodge", stat = "identity")+
  theme_bw() +
  geom_text(
    data = to_add_labels,
    aes(x = x_pos, y = y_pos, label = label, color = Year),
    vjust = 1,
    hjust = 1,
    size = 3.5,
    fontface = "plain",
    lineheight = 0.9,
    inherit.aes = FALSE
  ) + theme(legend.position = "top") +
  geom_text(
    data = to_add_labels,
    aes(x = x_pos, y = y_pos + 0.015, label = paste("Year", Year), color = Year),
    vjust = 1,
    hjust = 1,
    size = 4,
    fontface = "bold",
    inherit.aes = FALSE
  ) +
  scale_x_binned(n.breaks = max_numbers + 1, show.limits = TRUE) +
  labs(x = "Numbers",
       y = "Probability"
  ) +
  theme(legend.position = "top",
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        text = element_text(size = 12))
nibs_plt
#ggsave(paste0(fig_path, "/Nibs_C.png"), nibs_plt, width = 10, height = 6)

############### Combined with Nieces and Nephews
kin_full <- rbind(nibs_df_long, auncs_df_long)
stat_df <- kin_full %>%
  dplyr::group_by(Sex, Year) %>%
  dplyr::summarise(
    expectation = sum(numbers * prob),
    s2 = sum(numbers^2 * prob),
    s3 = sum(numbers^3 * prob),
    variance = pmax(0, s2 - expectation^2),
    sd = sqrt(variance),
    m3 = s3 + 2 * expectation^3 - 3 * expectation * s2,
    skew = dplyr::if_else(variance > .Machine$double.eps, m3 / (variance^1.5), 0),
    .groups = "drop"
  )
to_add <- stat_df %>% dplyr::select(Sex, Year, expectation, variance, skew)
max_prob <- max(kin_full$prob)
max_numbers <- max(kin_full$numbers)
to_add_labels <- to_add %>% group_by(Sex, Year) %>%
  summarise(
    label = paste0(
      "Mean: ", format(round(expectation[1], 2), nsmall = 2), "\n",
      "Var: ", format(round(variance[1], 2), nsmall = 2), "\n",
      "Skew: ", format(round(skew[1], 2), nsmall = 2)
    )
  ) %>%
  mutate(
    x_pos = max_numbers - 0.5,
    y_pos = max_prob * (1 - 0.2 * (row_number() - 1))
  ) %>%
  ungroup()
labeNN <- c("prob_niece" = "Nieces",
           "prob_neph" = "Nephews",
           "prob_aunt" = "Aunts",
           "prob_unc" = "Uncles")
nau <- kin_full %>%
  ggplot(aes(x = numbers, y = prob, color = Year, fill = Year)) +
  facet_wrap(~Sex, labeller = as_labeller(labeNN), nrow = 2) +
  geom_bar(position = "dodge", stat = "identity")+
  theme_bw() +
  geom_text(
    data = to_add_labels,
    aes(x = x_pos, y = y_pos, label = label, color = Year),
    vjust = 1,
    hjust = 1,
    size = 3.5,
    fontface = "plain",
    lineheight = 0.9,
    inherit.aes = FALSE
  ) + theme(legend.position = "top") +
  geom_text(
    data = to_add_labels,
    aes(x = x_pos, y = y_pos + 0.015, label = paste("Year", Year), color = Year),
    vjust = 1,
    hjust = 1,
    size = 4,
    fontface = "bold",
    inherit.aes = FALSE
  ) +
  labs(x = "Numbers",
       y = "Probability"
  ) + scale_x_continuous(breaks = seq(0,9)) +
  theme(legend.position = "top",
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        text = element_text(size = 12))
nau
fig_path <- "Results/Figures"
ggsave(paste0(fig_path, "/ANIbs_C_IND.png"), nau, width = 10, height = 9)

