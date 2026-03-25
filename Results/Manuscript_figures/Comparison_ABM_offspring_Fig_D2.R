library(readxl)
library(readr)
library(dplyr)
library(MASS)
library(tidyverse)

path_time <- function(time, replication){
  return(paste0("Sim/python_export/Kinship1/Time" , time , "replication" , replication , ".csv"))
}

kin_df <- data.frame()
for(replications in 1:500){
  rep_df <- do.call("rbind", lapply(2000:2069,function(x){readr::read_csv(path_time(x,replications))}))
  rep_df$sim_no <- replications
  kin_df <- rbind(kin_df, rep_df)
}

kin_df <- kin_df %>%
  as.data.frame() %>%
  magrittr::set_colnames(c("Year", "Kin", "Kin_ID", "Kin_Alive", "Kin_Age",
                           "Kin_Sex", "Age_Foc", "Sex_Foc", "Alive_Foc",
                           "Foc_ID", "Sim_No"))

##################### Daughters
dat_DAU <- kin_df %>% dplyr::filter(Kin == "Offspring")
dat_DAU$Alive <- as.numeric(dat_DAU$Kin_Alive)




## Expectations
df_mat_dau <- df_dau_full %>%
  mutate(X2 = prob_dau * numbers) %>%
  group_by(focal_age) %>%
  summarise(mean_dau = sum(X2)) %>%
  ungroup()
df_sim_dau <- dat_DAU %>%
  dplyr::group_by(Sim_No, Age_Foc, Foc_ID) %>%
  dplyr::summarise(alive = sum(Alive)) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(Age_Foc)%>%
  dplyr::summarise(alive = mean(alive))
df_sim_dau %>% rename(focal_age = Age_Foc, mean_dau = alive) %>%
  ggplot(aes(x = focal_age, y = mean_dau)) +
  geom_point() +
  geom_line(data = df_mat_dau, aes(y = mean_dau), color = "blue") +
  ylim(c(0,2)) + ggtitle("Simulation dots vs model blue: Offspring, Foc born 2000")

### Numbers
sim_df_DAU2 <- dat_DAU %>%
  dplyr::group_by(Foc_ID, Age_Foc, Sim_No) %>%
  dplyr::summarise(number = sum(Alive)) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(number, Sim_No, Foc_ID, Age_Foc) %>%
  dplyr::summarise(number = mean(number),
                   freq_number = n()) %>%
  dplyr::group_by(number, Age_Foc) %>%
  dplyr::summarise(rel_number = n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(Age_Foc) %>%
  dplyr::summarise(normaliser = sum(rel_number),
                   prob = rel_number/normaliser,
                   number = number) %>%
  dplyr::ungroup() %>%
  group_by(Age_Foc) %>%
  dplyr::summarise(X = number*prob,
                   X2 = number^2*prob,
                   X3 = number^3*prob,
                   expectation = sum(X),
                   variance = sum(X2) - expectation^2,
                   s2 = sum(X2),
                   s3 = sum(X3),
                   m3 = s3 + 2*expectation^3 - 3*expectation*s2,
                   skew = m3/((variance^(0.5))^(3)),
                   prob = prob,
                   cum_p = cumsum(prob),
                   number = number) %>%
  ungroup()
sim_df_DAU3 <- sim_df_DAU2 %>%
  dplyr::transmute(age_Focal = Age_Foc,
                   expectation = expectation,
                   variance = variance,
                   skew = skew,
                   kin = "Offspring",
                   method = "Microsimulation",
                   inv_cum_p_95 = ifelse(cum_p >= 0.95 , number, 20 ),
                   inv_cum_p_05 = ifelse(cum_p >= 0.05 , number, 20 ),
                   number = number,
                   prob = prob) %>%
  group_by(age_Focal) %>%
  summarise(number_q95 = min(inv_cum_p_95),
            number_q05 = min(inv_cum_p_05),
            age_Focal = age_Focal,
            expectation = expectation,
            variance = variance,
            skew = skew,
            number = number,
            prob = prob,
            kin = "Offspring",
            method = "Microsimulation")
df_dau_pmf <- df_dau_full
df_dau_pmf %>% head()
df_dau_pmf$X <- df_dau_pmf$numbers*df_dau_pmf$prob_dau
df_dau_pmf$X2 <- df_dau_pmf$numbers^2*df_dau_pmf$prob_dau
df_dau_pmf$X3 <- df_dau_pmf$numbers^3*df_dau_pmf$prob_dau
mat_df_DAU1 <- df_dau_pmf %>%
  dplyr::group_by(focal_age) %>%
  dplyr::summarise(expectation = sum(X),
                   s2 = sum(X2),
                   variance = s2 - expectation^2,
                   s3 = sum(X3),
                   m3 = s3 + 2*expectation^3 - 3*expectation*s2,
                   skew = m3/((variance^(0.5))^(3)),
                   cum_p = cumsum(prob_dau),
                   number = numbers,
                   prob = prob_dau) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(age_Focal = focal_age,
                   expectation = expectation,
                   variance = variance,
                   skew = skew,
                   kin = "Offspring",
                   method = "PMF model",
                   inv_cum_p_95 = ifelse(cum_p >= 0.95 , number, 20 ),
                   inv_cum_p_05 = ifelse(cum_p >= 0.05 , number, 20 ),
                   number = number,
                   prob = prob) %>%
  group_by(age_Focal) %>%
  summarise(number_q95 = min(inv_cum_p_95),
            number_q05 = min(inv_cum_p_05),
            age_Focal = age_Focal,
            expectation = expectation,
            variance = variance,
            skew = skew,
            number = number,
            prob = prob,
            kin = "Offspring",
            method = "PMF model")
DAU_comp_df <- rbind(sim_df_DAU3,mat_df_DAU1)
DAU_comp_df %>% filter(number < 8) %>% mutate(number = factor(number)) %>%
  dplyr::select(age_Focal, prob, number, kin, method) %>%
  filter(age_Focal<100) %>%
  ggplot() +
  facet_wrap(~kin) +
  geom_line(aes(x = age_Focal, y = prob, color = method, linetype = number ), size = 1)  +
  scale_color_manual(labels = c("Microsimulation","PMF model"), values = c("black","orange")) +
  theme_bw() + theme(legend.position = "top") + xlab("Age of Focal") +
  ylab("Probable no older sister") +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        legend.text = element_text(size = 12),
        legend.title = element_text(size=14)) +
  theme(strip.text = element_text(size = 14)) +
  guides(colour = guide_legend(nrow = 1,order = 1),
         shape = guide_legend(order = 3),
         linetype = guide_legend(order = 2)) +
  ylim(c(0,1))



### Plot both

com_plt <- DAU_comp_df %>%
  filter(number < 6) %>% mutate(number = factor(number)) %>%
  dplyr::select(age_Focal, prob, number, kin, method) %>%
  filter(age_Focal<100) %>%
  ggplot() +
  facet_wrap(~kin) +
  geom_line(aes(x = age_Focal, y = prob, color = method, linetype = number ), size = 1)  +
  scale_color_manual(labels = c("Microsimulation","PMF model"), values = c("black","orange")) +
  theme_bw() + theme(legend.position = "top") + xlab("Age of Focal") +
  ylab("Probable numbers of kin") +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        legend.text = element_text(size = 12),
        legend.title = element_text(size=14)) +
  theme(strip.text = element_text(size = 14)) +
  guides(colour = guide_legend(nrow = 1, order = 1),
         shape = guide_legend(order = 3),
         linetype = guide_legend(nrow = 1, order = 2)) +
  ylim(c(0,1))

com_plt

ggsave("Results/Figures/Sim_offs.png", com_plt, width = 8, height = 6)



### Runnign the matrix model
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
## Faster parallelising the code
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

df_dau_full <- data.frame()
for(age_focal in 0 : 70){

    year <- as.numeric(2000) + age_focal
    year_ch <- as.character(year)

    if(age_focal == 0){
      offs <- rep(0, 10)
      offs[1] <- 1
    }
    else{
      offs <- offs_PMF(age_focal,
                       0:max(0,(age_focal-11)),
                       mort_female_1938_2070,
                       mort_male_1938_2070,
                       fert_female_1938_2070,
                       fert_male_1938_2070,
                       10,
                       0.51,
                       year_ch,
                       "Female",
                       combined_sex = TRUE)}

    df_dau_full <- rbind(df_dau_full,
                         data.frame(numbers = seq(0, 9),
                                    prob_dau = offs,
                                    focal_age = age_focal,
                                    cohort = 2000,
                                    period = year_ch)
                         )
  }


df_dau_full %>% head()
df_dau_full %>%
  ggplot(aes(x = focal_age, y = prob_dau, color = factor(numbers))) +
  geom_line()


df_pars <- data.frame()
for(age_focal in 0 : 70){

  year <- as.numeric(2000) + age_focal
  year_ch <- as.character(year)

  prob_pars <- parents_PMF_cantorSpace(age_focal,
                                       seq( 10, 100 ),
                                       mort_female_1938_2070,
                                       mort_male_1938_2070,
                                       fert_female_1938_2070,
                                       fert_male_1938_2070,
                                       2,
                                       0.51,
                                       year_ch)
  prob_pars <- prob_pars[,1]
  df_pars <- rbind(df_pars, data.frame(        focal_age = age_focal,
                                               numbers = seq(0, 1),
                                               prob_mother = prob_pars[1:2],
                                               prob_dad = prob_pars[3:4],
                                               cohort = 2000,
                                               period = year_ch
  ) )



}

df_pars %>% head()
df_pars %>%
  ggplot(aes(x = focal_age, y = prob_mother, color = factor(numbers))) +
  geom_line() + geom_point(aes(y = prob_dad))

