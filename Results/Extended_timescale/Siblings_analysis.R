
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

########### By age of Focal ######################

library(future)
library(foreach)
library(doParallel)

# Create cluster with 12 cores
cl <- makeCluster(12, outfile = "debug.txt")

# Register the cluster
registerDoParallel(cl)

# Load required packages on each worker node
clusterEvalQ(cl, {
  library(dplyr)
  library(tidyr)
  # Add any other packages your functions need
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
year_series <- seq(1940,1970)
#year_series <- seq(1970,2020)
#year_series <- c(2020,2021)
year_series <- seq(2022,2070)
year_series_ch <- as.character(year_series)
df_sibs_full <- data.frame()
df_sibs_full <- foreach(cohort = year_series_ch,
                              .combine = "rbind",
                              .inorder = FALSE,
                              .packages = c("dplyr")) %:%  #  for nested loops
  foreach(age_focal = 0 : min(40 , (2070 - as.numeric(cohort)) ), .combine = "rbind") %dopar% {

    year <- as.numeric(cohort) + age_focal
    year_ch <- as.character(year)

    osibs <- os_PMF_optimised_2(age_focal,
                               (age_focal+1):min(100,(age_focal+mother_fertile_range_max+1)),
                               mort_female_1938_2070,
                               mort_male_1938_2070,
                               fert_female_1938_2070,
                               fert_male_1938_2070,
                               7,
                               0.51,
                               year_ch,
                               combined_sex = FALSE)
    osibs <- osibs[,1]
    if(age_focal == 0){ysibs <- c(1,rep(0,6),1,rep(0,6))}
    else{
    ysibs <- ys_PMF_optimised_2(age_focal,
                               max(0,age_focal-mother_fertile_range_max-1):(age_focal-1),
                               mort_female_1938_2070,
                               mort_male_1938_2070,
                               fert_female_1938_2070,
                               fert_male_1938_2070,
                               7,
                               0.51,
                               year_ch,
                               combined_sex = FALSE)
    ysibs <- ysibs[,1]}




    data.frame(
      numbers = seq(0, 6),
      prob_sis = convoluion_nth(2, list(osibs[1:7], ysibs[1:7])),
      prob_bro = convoluion_nth(2, list(osibs[8:14], ysibs[8:14])),
      focal_age = age_focal,
      cohort = cohort,
      period = year_ch
    )
  }

df_sibs_full
saveRDS(df_sibs_full, "Results/Sibs_F0_40_coh_2022_2070_full.Rds")

#saveRDS(df_sibs_full, "Results/Sibs_F0_40_coh_1970_2020_full.Rds")
#saveRDS(df_sibs_full, "Results/Sibs_F0_40_coh_1940_1970_full.Rds")
#saveRDS(df_sibs_full, "Results/Sibs_F0_40_coh_2020_2021_full.Rds")

df1 <- read_rds("Results/Sibs_F0_40_coh_1940_1970_full.Rds")
df2 <- read_rds("Results/Sibs_F0_40_coh_1970_2020_full.Rds")
df3 <- read_rds("Results/Sibs_F0_40_coh_2020_2021_full.Rds")
df4 <- read_rds("Results/Sibs_F0_40_coh_2022_2070_full.Rds")
df4 %>% head()

df_sibs_full <- rbind(df1,
                      df2 %>% filter(period > 1970),
                      df3 %>% filter(period == 2021),
                      df4)


df_sibs_full$cohort <- as.numeric(df_sibs_full$cohort)
df_sibs_full$period <- as.numeric(df_sibs_full$period)
df_sibs_full$focal_age <- as.numeric(df_sibs_full$focal_age)

df_sibs_full <- df_sibs_full %>%
  reshape2::melt(id = c("numbers", "cohort", "focal_age", "period")) %>%
  dplyr::mutate(prob = value,
         sex = variable)



df_sibs_full %>% filter(cohort == 2060) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs))+
  geom_line(aes(linetype = as.factor(cohort))) + theme_bw() +
  labs(y = "Probability",
       x = "Age of typical Focal sampled from population",
       color = "Number of kin",
       linetype = "Time period") +
        theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1))


df_sibs_full_long <- df_sibs_full %>%
  reshape2::melt(id = c("numbers", "sex", "focal_age", "prob")) %>%
  transmute(numbers = numbers,
            prob = prob,
            sex = sex,
            focal_age = focal_age,
            time_analysis = variable,
            Year = value)



################ FIgs

fig_path <- "Results/Figures"

labe <- c("prob_sis" = "Sisters",
          "prob_bro" = "Brothers",
          "period" = "Period",
          "cohort" = "Cohort of birth")

sibs_coh_per_plt <- df_sibs_full_long %>%
  filter(Year %in% seq(1980, 2040, 20),
           numbers < 4) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_grid(time_analysis ~ sex, scales = "free_y", labeller = as_labeller(labe)) +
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


sibs_coh_per_plt
ggsave(paste0(fig_path, "/Siblings_PC.png"), sibs_coh_per_plt, width = 10, height = 8)



