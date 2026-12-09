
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

######## Explore the probabilities of deaths:

### looks at mortality during the war (WWII)
m_df_female <- do.call("rbind", lapply(1:length(mort_female_1938_2070), function(x){
  sx <- mort_female_1938_2070[[x]]$u_vec
  year <- mort_female_1938_2070[[x]]$year
  df <- data.frame(suv_prob = sx,
                   period = year,
                   age = seq(0,100),
                   sex = "Female")
}
)
)
m_df_male <- do.call("rbind", lapply(1:length(mort_female_1938_2070), function(x){
  sx <- mort_male_1938_2070[[x]]$u_vec
  year <- mort_male_1938_2070[[x]]$year
  df <- data.frame(suv_prob = sx,
                   period = year,
                   age = seq(0,100),
                   sex = "Male")
}
)
)
WWII_mort_plt <- rbind(m_df_female, m_df_male) %>% filter(period %in% seq(1930, 1960) ) %>%
  ggplot(aes(x = age, y = log(1-suv_prob), color = period)) +
  geom_line(aes(group = factor(period))) + facet_wrap(~sex) +
    theme(legend.position = "top")
WWII_mort_plt
mother_fertile_range_max <- which(fert_female_1938_2070[[1]][["f_vec"]]>0) %>% length()
year_series <- seq(1951,2020)
year_series_ch <- as.character(year_series)
library(future)
library(foreach)
library(doParallel)
cl <- makeCluster(12, outfile = "debug.txt")
registerDoParallel(cl)
clusterEvalQ(cl, {
  library(dplyr)
  library(tidyr)
})
clusterEvalQ(cl, {
  r_files <- list.files("R/", pattern = "\\.R$", full.names = TRUE, recursive = TRUE)
  for(file in r_files) {
    tryCatch({
      source(file)
      cat("Sourced:", file, "\n")
    }, error = function(e) {
      cat("Error sourcing", file, ":", conditionMessage(e), "\n")
    })
  }
})
df_sib_deaths <- data.frame()
age_focal_fixed <- 50
df_sib_deaths <- foreach(cohort = c("1920" , "1960" , "2000"),
                         .combine = "rbind", .inorder = FALSE) %dopar% {
   year <- as.numeric(cohort) + age_focal_fixed
   year_ch <- as.character(year)
   osibs <- os_PMD_optimised_con(age_focal_fixed,
                              mort_female_1938_2070,
                              mort_male_1938_2070,
                              fert_female_1938_2070,
                              fert_male_1938_2070,
                              7,
                              0.55,
                              year_ch)
   ysibs <- ys_PMD_optimised_con_IND(age_focal_fixed,
                              mort_female_1938_2070,
                              mort_male_1938_2070,
                              fert_female_1938_2070,
                              fert_male_1938_2070,
                              7,
                              0.55,
                              year_ch)
   osibs_death <- osibs[[1]]
   ysibs_death <- ysibs[[1]]
   osibs_ever_born <- osibs[[2]]
   ysibs_ever_born <- ysibs[[2]]
   temp <- rbind(
     data.frame(numbers = seq(0, 6),
                 prob_Ysis = ysibs_death[1:7],
                 prob_Ybro = ysibs_death[8:14],
                 prob_Osis = osibs_death[1:7],
                 prob_Obro = osibs_death[8:14],
                 focal_age = age_focal_fixed,
                 cohort = cohort,
                 type = "Conditional deaths")   ,
     data.frame(numbers = seq(0, 6),
                 prob_Ysis = ysibs_ever_born[1:7],
                 prob_Ybro = ysibs_ever_born[8:14],
                 prob_Osis = osibs_ever_born[1:7],
                 prob_Obro = osibs_ever_born[8:14],
                 focal_age = age_focal_fixed,
                 cohort = cohort,
                 type = "Prob ever born")
     )
   temp
}

saveRDS(df_sib_deaths, "Results/Sib_deaths_F50_coh_19206000_conditional_IND.Rds")
df_sib_deaths <- readr::read_rds("Results/Sib_deaths_F50_coh_19206000_conditional_IND.Rds")
df_sib_deaths$cohort <- as.numeric(df_sib_deaths$cohort)
df_sib_deaths$focal_age <- as.numeric(df_sib_deaths$focal_age)
df_sib_deaths
age_focal_fixed <- 50
c_deaths_full <- data.frame()
for(ch in c(1920, 1960, 2000)){

  df_new <- df_sib_deaths %>% filter(cohort == ch)

  ## females
  sis_cd <- df_new %>% filter(type == "Conditional deaths") %>%
    dplyr::select(numbers, prob_Ysis, prob_Osis)
  sis_eb <- df_new %>% filter(type == "Prob ever born") %>%
    dplyr::select(numbers, prob_Ysis, prob_Osis)

  prob_some_YS_no_OS <- (1 - sis_eb$prob_Ysis[1])*sis_eb$prob_Osis[1]
  prob_no_YS_some_OS <- (1 - sis_eb$prob_Osis[1])*sis_eb$prob_Ysis[1]
  prob_OS_and_YS <- (1 - sis_eb$prob_Osis[1])*(1 - sis_eb$prob_Ysis[1])
  norm_prob_some_sis <- 1 - sis_eb$prob_Ysis[1]*sis_eb$prob_Osis[1]

  prob_sis <- (1/norm_prob_some_sis)*
    (prob_some_YS_no_OS*sis_cd$prob_Ysis+prob_no_YS_some_OS*sis_cd$prob_Osis+prob_OS_and_YS*convoluion_nth(2, list(sis_cd$prob_Ysis,sis_cd$prob_Osis)))
  temp_female <- data.frame(cohort = ch,
                            focal_age = age_focal_fixed,
                            numbers = seq(0,6),
                            prob = prob_sis,
                            sex = "Female")
  ## males
  bro_cd <- df_new %>% filter(type == "Conditional deaths") %>%
    dplyr::select(numbers, prob_Ybro, prob_Obro)
  bro_eb <- df_new %>% filter(type == "Prob ever born") %>%
    dplyr::select(numbers, prob_Ybro, prob_Obro)

  prob_some_YB_no_OB <- (1 - bro_eb$prob_Ybro[1])*bro_eb$prob_Obro[1]
  prob_no_YB_some_OB <- (1 - bro_eb$prob_Obro[1])*bro_eb$prob_Ybro[1]
  prob_OB_and_YB <- (1 - bro_eb$prob_Obro[1])*(1 - bro_eb$prob_Ybro[1])
  norm_prob_some_bro <- 1 - bro_eb$prob_Ybro[1]*bro_eb$prob_Obro[1]

  prob_bro <- (1/norm_prob_some_bro)*
    (prob_some_YB_no_OB*bro_cd$prob_Ybro + prob_no_YB_some_OB*bro_cd$prob_Obro + prob_OB_and_YB*convoluion_nth(2, list(bro_cd$prob_Ybro,bro_cd$prob_Obro)))
  temp_male <- data.frame(cohort = ch,
                            focal_age = age_focal_fixed,
                            numbers = seq(0,6),
                            prob = prob_bro,
                            sex = "Male")

  con_df <- rbind(temp_female, temp_male)
  c_deaths_full <- rbind(c_deaths_full, con_df)
}

c_deaths_full %>% filter(cohort %in% c(1920,2000))

## import the unconditional data and join
df_sib_deaths_unc <- data.frame()
age_focal_fixed <- 50
df_sib_deaths_unc <- foreach(cohort = c("1920" , "1960" , "2000"),
                         .combine = "rbind", .inorder = FALSE) %dopar% {
                           year <- as.numeric(cohort) + age_focal_fixed
                           year_ch <- as.character(year)
                           osibs <- os_PMD_optimised(age_focal_fixed, (age_focal_fixed+1):99,
                                                         mort_female_1938_2070,
                                                         mort_male_1938_2070,
                                                         fert_female_1938_2070,
                                                         fert_male_1938_2070,
                                                         7,
                                                         0.55,
                                                         year_ch,
                                                         FALSE)
                           ysibs <- ys_PMD_optimised_IND(age_focal_fixed, 0 :(age_focal_fixed-1),
                                                             mort_female_1938_2070,
                                                             mort_male_1938_2070,
                                                             fert_female_1938_2070,
                                                             fert_male_1938_2070,
                                                             7,
                                                             0.55,
                                                             year_ch,
                                                             FALSE)
                           osibs_death <- osibs[,1]
                           ysibs_death <- ysibs

                           temp <- data.frame(numbers = seq(0, 6),
                                        prob_Ysis = ysibs_death[1:7],
                                        prob_Ybro = ysibs_death[8:14],
                                        prob_Osis = osibs_death[1:7],
                                        prob_Obro = osibs_death[8:14],
                                        focal_age = age_focal_fixed,
                                        cohort = cohort,
                                        type = "Unconditional deaths")
                           temp
                         }

df_sib_deaths_unc %>% head()
saveRDS(df_sib_deaths_unc, "Results/Sib_deaths_F50_coh_19206000_unconditional_IND.Rds")

df_sib_deaths_unc %>% head()
df_sib_deaths_unc %>% filter(cohort==2000) %>% pull(prob_Ysis) %>% sum()

c_deaths_unc <- df_sib_deaths_unc
#c_deaths_unc <-  readr::read_rds("Results/Sib_deaths_F50_coh_19206000_unconditional.Rds")
c_deaths_unc %>% head()
c_deaths_unc %>% filter(cohort %in% c(1920,2000))
c_deaths_unc %>% head()
c_deaths_uncL <- c_deaths_unc %>%
  dplyr::filter(cohort %in% c(1920, 1960, 2000)) %>%
  tidyr::pivot_longer(
    cols = c(prob_Ysis, prob_Ybro, prob_Osis, prob_Obro),
    names_to = "sex",
    values_to = "prob"
  ) %>%
  dplyr::transmute(
    cohort = cohort,
    focal_age = focal_age,
    numbers = numbers,
    prob = prob,
    sex = sex,
    type = "unconditional"
  )

c_deaths_uncL <- c_deaths_uncL %>% pivot_wider(names_from = sex, values_from = prob)
c_deaths_uncL %>% head()
c_deaths_uncL <- c_deaths_uncL %>%
  group_by(cohort, focal_age) %>%
  mutate(prob_sis_t = convoluion_nth(2, list(prob_Ysis, prob_Osis) ),
         prob_bro_t = convoluion_nth(2, list(prob_Ybro, prob_Obro) )) %>%
  dplyr::select(cohort, focal_age, numbers, prob_sis_t, prob_bro_t) %>%
  reshape2::melt(id = c("cohort", "focal_age", "numbers")) %>%
  transmute(cohort = cohort,
            focal_age = focal_age,
            numbers = numbers,
            sex = variable,
            prob = value,
            type = "unconditional")


c_deaths_uncL$sex <- ifelse(( c_deaths_uncL$sex == "prob_bro_t" ) , "Male", "Female")
c_deaths_uncL %>% head()

la <- c(`50` = "Focal 50",
        "2000" = "Cohort 2000" ,
        "1960" = "Cohort 1960" ,
        "1920" = "Cohort 1920" ,
        "Female" = "Sister",
        "Male" = "Brother")

sdeath <- rbind(c_deaths_uncL, c_deaths_full %>% mutate(type = "conditional")) %>%
  filter(numbers < 4) %>%
  ggplot(aes(x = numbers, y = prob, color = type, fill = type)) +
  facet_grid(~focal_age~sex~cohort, labeller = as_labeller(la)) +
  geom_bar(position = "dodge", stat = "identity") + theme_bw() +
  theme(legend.position = "top") +
  labs(fill = "Probability of kin-loss", color = "Probability of kin-loss",
       x = "Numbers", y = "Probability") +
  theme(legend.position = "top",
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        text = element_text(size = 12))
sdeath
ggsave(paste0(fig_path, "/Sibs_mx_con_uncon_cohort_IND.png"), sdeath, width = 10, height = 6)









############# Last fugre


######
df_sib_deaths_full <- data.frame()
df_sib_deaths_full <- foreach(cohort = c("1920", "1940", "1960", "1980", "2000", "2020"),
                              .combine = "rbind",
                              .inorder = FALSE,
                              .packages = c("dplyr")) %:%  # Use %:% for nested loops
  foreach(age_focal = 10:50, .combine = "rbind") %dopar% {

    year <- as.numeric(cohort) + age_focal
    year_ch <- as.character(year)
    osibs <- os_PMD_optimised_con(age_focal,
                                  mort_female_1938_2070,
                                  mort_male_1938_2070,
                                  fert_female_1938_2070,
                                  fert_male_1938_2070,
                                  7,
                                  0.55,
                                  year_ch)
    ysibs <- ys_PMD_optimised_con_IND(age_focal,
                                  mort_female_1938_2070,
                                  mort_male_1938_2070,
                                  fert_female_1938_2070,
                                  fert_male_1938_2070,
                                  7,
                                  0.55,
                                  year_ch)

    osibs_death <- osibs[[1]]
    ysibs_death <- ysibs[[1]]

    osibs_ever_born <- osibs[[2]]
    ysibs_ever_born <- ysibs[[2]]

    rbind(
      data.frame(numbers = seq(0, 6),
                 prob_Ysis = ysibs_death[1:7],
                 prob_Ybro = ysibs_death[8:14],
                 prob_Osis = osibs_death[1:7],
                 prob_Obro = osibs_death[8:14],
                 focal_age = age_focal,
                 cohort = cohort,
                 type = "Conditional deaths")   ,
      data.frame(numbers = seq(0, 6),
                 prob_Ysis = ysibs_ever_born[1:7],
                 prob_Ybro = ysibs_ever_born[8:14],
                 prob_Osis = osibs_ever_born[1:7],
                 prob_Obro = osibs_ever_born[8:14],
                 focal_age = age_focal,
                 cohort = cohort,
                 type = "Prob ever born")
    )
  }

df_sib_deaths_full %>% head()
saveRDS(df_sib_deaths_full, "Results/Sib_deaths_F10_50_coh_1920_2020_conditional_IND.Rds")

stopCluster(cl)
stopImplicitCluster()

df_sib_deaths_full <- readr::read_rds("Results/Sib_deaths_F10_50_coh_1920_2020_conditional_IND.Rds")
df_sib_deaths_full %>% head()
df_sib_deaths_full$cohort <- as.numeric(df_sib_deaths_full$cohort)
df_sib_deaths_full$focal_age <- as.numeric(df_sib_deaths_full$focal_age)
c_deaths_full <- data.frame()
for(ch in seq(1920,2020,20)){
  for(age_f in seq(10,50,1)){
  df_new <- df_sib_deaths_full %>% filter(cohort == ch, focal_age == age_f)

  ## females
  sis_cd <- df_new %>% filter(type == "Conditional deaths") %>%
    dplyr::select(numbers, prob_Ysis, prob_Osis)
  sis_eb <- df_new %>% filter(type == "Prob ever born") %>%
    dplyr::select(numbers, prob_Ysis, prob_Osis)

  prob_some_YS_no_OS <- (1 - sis_eb$prob_Ysis[1])*sis_eb$prob_Osis[1]
  prob_no_YS_some_OS <- (1 - sis_eb$prob_Osis[1])*sis_eb$prob_Ysis[1]
  prob_OS_and_YS <- (1 - sis_eb$prob_Osis[1])*(1 - sis_eb$prob_Ysis[1])
  norm_prob_some_sis <- 1 - sis_eb$prob_Ysis[1]*sis_eb$prob_Osis[1]

  prob_sis <- (1/norm_prob_some_sis)*
    (prob_some_YS_no_OS*sis_cd$prob_Ysis+prob_no_YS_some_OS*sis_cd$prob_Osis+prob_OS_and_YS*convoluion_nth(2, list(sis_cd$prob_Ysis,sis_cd$prob_Osis)))
  temp_female <- data.frame(cohort = ch,
                            focal_age = age_f,
                            numbers = seq(0,6),
                            prob = prob_sis,
                            sex = "Female")
  ## males
  bro_cd <- df_new %>% filter(type == "Conditional deaths") %>%
    dplyr::select(numbers, prob_Ybro, prob_Obro)
  bro_eb <- df_new %>% filter(type == "Prob ever born") %>%
    dplyr::select(numbers, prob_Ybro, prob_Obro)

  prob_some_YB_no_OB <- (1 - bro_eb$prob_Ybro[1])*bro_eb$prob_Obro[1]
  prob_no_YB_some_OB <- (1 - bro_eb$prob_Obro[1])*bro_eb$prob_Ybro[1]
  prob_OB_and_YB <- (1 - bro_eb$prob_Obro[1])*(1 - bro_eb$prob_Ybro[1])
  norm_prob_some_bro <- 1 - bro_eb$prob_Ybro[1]*bro_eb$prob_Obro[1]

  prob_bro <- (1/norm_prob_some_bro)*
    (prob_some_YB_no_OB*bro_cd$prob_Ybro + prob_no_YB_some_OB*bro_cd$prob_Obro + prob_OB_and_YB*convoluion_nth(2, list(bro_cd$prob_Ybro,bro_cd$prob_Obro)))
  temp_male <- data.frame(cohort = ch,
                          focal_age = age_f,
                          numbers = seq(0,6),
                          prob = prob_bro,
                          sex = "Male")

  con_df <- rbind(temp_female, temp_male)
  c_deaths_full <- rbind(c_deaths_full, con_df)}
}

la3 <- c("1920" = "1920 Cohort" ,
        "1940" = "1940 Cohort" ,
        "1960" = "1960 Cohort" ,
        "1980" = "1980 Cohort" ,
        "2000" = "2000 Cohort" ,
        "2020" = "2020 Cohort" ,
        "Female" = "Sister",
        "Male" = "Brother")


pltc <- c_deaths_full %>% mutate(type = "conditional") %>%
  filter(numbers %in% c(1,2)) %>%
  ggplot(aes(x = focal_age, y = prob)) +
  facet_wrap(~sex) +
  geom_line(aes(linetype = factor(numbers),
                color = factor(cohort))) + theme_bw() +
  theme(legend.position = "top") +
  labs(y = "Conditinal probability of losing a kin",
       color = "Cohort",
       linetype = "Numbers",
       x = "Age of Focal") +
  theme(legend.position = "top",
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        text = element_text(size = 12)) +
  guides(color = guide_legend(nrow = 1),
         linetype = guide_legend(nrow = 1))

pltc
ggsave(paste0(fig_path, "/Sibs_mx_con_cohort_ageF_IND.png"), pltc, width = 10, height = 6)
