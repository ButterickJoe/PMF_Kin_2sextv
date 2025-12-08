

library(readr)
library(ggplot2)
library(dplyr)

mv1 <- readr::read_rds("data/female_mort_vecs_1922_2070.Rds")
mv2 <- readr::read_rds("data/male_mort_vecs_1922_2070.Rds")
fv1 <- readr::read_rds("data/female_fert_vecs_1938_2070.Rds")
fv2 <- readr::read_rds("data/male_fert_vecs_1938_2070.Rds")


fv1[[1]]$year
fv2[[1]]$year
mv1[[2]]$year
mv2[[1]]$year

mort_start <- which(sapply(1:length(mv1), function(x){mv1[[x]]$year}) == fv1[[1]]$year)

mv1[2:10]
mort_female_1938_2070 <- mv1[mort_start:length(mv1)]
mort_male_1938_2070 <- mv2[mort_start:length(mv2)]
fert_female_1938_2070 <- fv1
fert_male_1938_2070 <- fv2
fert_male_1938_2070

mort_female_1938_2070
mort_male_1938_2070



mother_fertile_range_max <- which(fert_female_1938_2070[[1]][["f_vec"]]>0) %>% length()



#####################

year_series <- seq(1940,2020)
year_series_ch <- as.character(year_series)
pars_df <- data.frame()
pars_df <- foreach(cohort = year_series_ch,
                   .combine = "rbind",
                   .inorder = FALSE,
                   .packages = c("dplyr")) %:%  #  for nested loops
    foreach(age_focal = 0 : 50, .combine = "rbind") %dopar% {

    year <- as.numeric(cohort) + age_focal
    year_ch <- as.character(year)

    prob_pars <- parents_PMF_cantorSpace(age_focal,
                                         seq( min((age_focal+14),100), min(100,(age_focal+60)) ),
                                         mort_female_1938_2070,
                                         mort_male_1938_2070,
                                         fert_female_1938_2070,
                                         fert_male_1938_2070,
                                         7,
                                         0.51,
                                         year_ch)

    data.frame(        focal_age = age_focal,
                       numbers = seq(0, 6),
                       prob_mother = prob_pars[1:7],
                       prob_dad = prob_pars[8:14],
                       cohort = cohort,
                       period = year_ch
               )


}

pars_df %>% head()
saveRDS(pars_df, "Results/Pars_F0_50_coh_1940_2020_full.Rds")
pars_df$period <- as.numeric(pars_df$period)
pars_df$cohort <- as.numeric(pars_df$cohort)
pars_df$focal_age <- as.numeric(pars_df$focal_age)

pars_df <- pars_df %>%
  reshape2::melt(id = c("numbers", "cohort", "focal_age", "period")) %>%
  mutate(prob = value,
         sex = variable)

pars_df_long <- pars_df %>%
  reshape2::melt(id = c("numbers", "sex", "focal_age", "prob")) %>%
  transmute(numbers = numbers,
            prob = prob,
            sex = sex,
            focal_age = focal_age,
            time_analysis = variable,
            Year = value)

fig_path <- "Results/Figures"


labeP <- c("prob_mother" = "Mother",
          "prob_dad" = "Father",
          "period" = "Period",
          "cohort" = "Cohort of birth")

pars_plt <- pars_df_long %>%
  filter(Year %in% seq(1990, 2060, 30),
         numbers %in% c(0,1)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_grid(time_analysis ~ sex, scales = "free_y",
             labeller = as_labeller(labeP))+
  geom_line(aes(linetype = as.factor(Year))) + theme_bw() +
  labs(color = "Numbers",
       linetype = "Year",
       x = "Age of Focal",
       y = "Probability") +
  theme(legend.position = "top",
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        text = element_text(size = 12))

pars_plt
ggsave(paste0(fig_path, "/Parents_PC.png"), pars_plt, width = 10, height = 8)



####################

g_pars_df <- data.frame()
g_pars_df <- foreach(cohort = c("1980", "2000", "2020"),
                     .combine = "rbind",
                     .inorder = FALSE,
                     .packages = c("dplyr")) %:%  #  for nested loops
    foreach(age_focal = 0 : 20, .combine = "rbind") %dopar% {


    year <- as.numeric(cohort) + age_focal
    year_ch <- as.character(year)

    prob_g_pars <- grandparents_PMF_cantorSpace(age_focal, seq(min((age_focal+28),100), 100),
                                                mort_female_1938_2070,
                                                mort_male_1938_2070,
                                                fert_female_1938_2070,
                                                fert_male_1938_2070,
                                                7,
                                                0.51,
                                                year_ch)

    data.frame(        focal_age = age_focal,
                       numbers = seq(0, 6),
                       prob_gmother = prob_g_pars[1:7],
                       prob_gdad = prob_g_pars[8:14],
                       cohort = cohort,
                       period = year_ch
                  )

}

g_pars_df %>% head()
saveRDS(g_pars_df, "Results/GPars_F0_20_coh_1980_2020.Rds")

g_pars_df <- readr::read_rds("Results/GPars_F0_20_coh_1980_2020.Rds")

df_tv_gpars <- g_pars_df
df_tv_gpars$period <- as.numeric(df_tv_gpars$period)
df_tv_gpars$cohort <- as.numeric(df_tv_gpars$cohort)
df_tv_gpars$focal_age <- as.numeric(df_tv_gpars$focal_age)

df_tv_gpars <- df_tv_gpars %>%
  reshape2::melt(id = c("numbers", "cohort", "focal_age", "period")) %>%
  mutate(prob = value,
         sex = variable)

labeGP <- c("prob_gmother" = "Grandmothers",
            "prob_gdad" = "Grandfathers")

g_pars_plt <- df_tv_gpars %>%
  filter(numbers %in% seq(0, 2)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_wrap(~ sex, scales = "free_x",
             labeller = as_labeller(labeGP))+
  geom_line(aes(linetype = as.factor(cohort))) + theme_bw() +
  labs(color = "Numbers",
       linetype = "Cohort",
       x = "Age of Focal",
       y = "Probability") +
  theme(legend.position = "top",
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        text = element_text(size = 12))

g_pars_plt

df_tv_gpars %>% filter(focal_age == 0)

ggsave(paste0(fig_path, "/GParents_PC.png"), g_pars_plt, width = 10, height = 6)

