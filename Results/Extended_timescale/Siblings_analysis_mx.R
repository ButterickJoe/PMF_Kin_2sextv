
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
#year_series <- 2020
year_series_ch <- as.character(year_series)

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
df_sib_deaths <- data.frame()
age_focal_fixed <- 50
df_sib_deaths <- foreach(cohort = c("1920","1960","2000"),
                         .combine = "rbind", .inorder = FALSE) %dopar% {

   year <- as.numeric(cohort) + age_focal_fixed
   year_ch <- as.character(year)

   osibs <- os_PMD_optimised(age_focal_fixed,
                              (age_focal_fixed+1):(age_focal_fixed+32),
                              mort_female_1938_2070,
                              mort_male_1938_2070,
                              fert_female_1938_2070,
                              fert_male_1938_2070,
                              7,
                              0.55,
                              year_ch,
                              combined_sex = FALSE)
   ysibs <- ys_PMD_optimised(age_focal_fixed,
                              19:(age_focal_fixed-1),
                              mort_female_1938_2070,
                              mort_male_1938_2070,
                              fert_female_1938_2070,
                              fert_male_1938_2070,
                              7,
                              0.55,
                              year_ch,
                              combined_sex = FALSE)
   osibs <- osibs[,1]
   ysibs <- ysibs[,1]
   temp <- data.frame(
     numbers = seq(0, 6),
     prob_sis = convoluion_nth(2 , list(ysibs[1:7], osibs[1:7])),
     prob_bro = convoluion_nth(2 , list(ysibs[8:14], osibs[8:14])),
     focal_age = age_focal_fixed,
     cohort = cohort
   )

   temp
}

# Stop the cluster
stopCluster(cl)
stopImplicitCluster()

df_sib_deaths

saveRDS(df_sib_deaths, "Results/Sib_deaths_F50_coh_19206000_unconditional.Rds")

df_sib_deaths$cohort <- as.numeric(df_sib_deaths$cohort)
df_sib_deaths$focal_age <- as.numeric(df_sib_deaths$focal_age)

df_sib_deaths <- df_sib_deaths %>%
  reshape2::melt(id = c("numbers","cohort","focal_age")) %>%
  dplyr::mutate(prob = value,
                sex = variable)
df_sib_deaths

f_labs <- c("prob_sis" = "Sisters",
            "prob_bro" = "Brothers")

df_sib_deaths %>%
  ggplot(aes(x = numbers, y = prob, color = as.factor(cohort), fill = as.factor(cohort))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs))+
  geom_bar(position = "dodge", stat = "identity") + theme_bw() +
  labs(y = "Probability Focal at 50 has experienced 'X' deaths of kin",
       x = "X",
       color = "Cohort",
       fill = "Cohort") +
        theme(text = element_text(size=13),
        strip.text = element_text(size=13),
        axis.text.x = element_text(size = 13),
        axis.title.x = element_text(size = 13),
        axis.text.y = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        legend.position = "top") + ylim(c(0,1)) +
  scale_x_continuous(breaks = c(0,1,2,3,4,5,6))









########### By age of Focal ######################

df_sib_deaths_full <- data.frame()
df_sib_deaths_full <- foreach(cohort = c("1920", "1930", "1940", "1950"),
                              .combine = "rbind",
                              .inorder = FALSE,
                              .packages = c("dplyr")) %:%  # Use %:% for nested loops
  foreach(age_focal = 10:50, .combine = "rbind") %dopar% {

    year <- as.numeric(cohort) + age_focal
    year_ch <- as.character(year)

    osibs <- os_PMD_optimised1(age_focal, 0,
                              (age_focal+1):(age_focal+mother_fertile_range_max),
                              mort_female_1938_2070,
                              mort_male_1938_2070,
                              fert_female_1938_2070,
                              fert_male_1938_2070,
                              7,
                              0.55,
                              year_ch,
                              combined_sex = FALSE)

    ysibs <- ys_PMD_optimised1(age_focal, 0,
                              0:(age_focal-1),
                              mort_female_1938_2070,
                              mort_male_1938_2070,
                              fert_female_1938_2070,
                              fert_male_1938_2070,
                              7,
                              0.55,
                              year_ch,
                              combined_sex = FALSE)

    osibs <- osibs[,1]
    ysibs <- ysibs[,1]

    data.frame(
      numbers = seq(0, 6),
      prob_sis = convoluion_nth(2, list(osibs[1:7], ysibs[1:7])),
      prob_bro = convoluion_nth(2, list(osibs[8:14], ysibs[8:14])),
      focal_age = age_focal,
      cohort = cohort
    )
  }



saveRDS(df_sib_deaths_full, "Results/Sib_deaths_F10_50_coh_1920_2000.Rds")

df_sib_deaths_full <- readr::read_rds("Results/Sib_deaths_F10_50_coh_1920_2000.Rds")
df_sib_deaths_full %>% head()

df_sib_deaths_full$cohort <- as.numeric(df_sib_deaths_full$cohort)
df_sib_deaths_full$focal_age <- as.numeric(df_sib_deaths_full$focal_age)

df_sib_deaths_full <- df_sib_deaths_full %>%
  reshape2::melt(id = c("numbers","cohort","focal_age")) %>%
  dplyr::mutate(prob = value,
                sex = variable)

df_sib_deaths_full %>% head()


f_labs <- c("prob_sis" = "Sisters",
            "prob_bro" = "Brothers")


sdeath <- df_sib_deaths_full %>% filter(numbers < 4) %>%
  ggplot(aes(x = focal_age, y = prob, color = factor(numbers))) +
  facet_wrap(~sex, labeller = as_labeller(f_labs)) + geom_line(aes(linetype = factor(cohort))) + theme_bw() +
  labs(y = "Probability",
       x = "Age of typical Focal sampled from population",
       color = "Number of kin deaths",
       linetype = "Time period") +
  ggplot2::theme(text = element_text(size=13),
                 strip.text = element_text(size=13),
                 axis.text.x = element_text(size = 13),
                 axis.title.x = element_text(size = 13),
                 axis.text.y = element_text(size = 13),
                 axis.title.y = element_text(size = 13),
                 legend.position = "top") + ylim(c(0,1))

ggsave("tests/EPC_sibs_deaths.png", sdeath, width = 8, height = 5)

########### Conditional

os_PMD_optimised_con(10, 0,
                  (10+1):(10+20),
                  mort_female_1938_2070,
                  mort_male_1938_2070,
                  fert_female_1938_2070,
                  fert_male_1938_2070,
                  7,
                  0.55,
                  "2020",
                  combined_sex = FALSE) %>% sum()
