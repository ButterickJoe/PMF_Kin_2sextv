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

kin_df <- readr::read_rds("Sim_kin_network_rep_1_500.Rds")
kin_df %>% head()
kin_df <- kin_df %>%
  as.data.frame() %>%
  magrittr::set_colnames(c("Year", "Kin", "Kin_ID", "Kin_Alive", "Kin_Age",
                           "Kin_Sex", "Age_Foc", "Sex_Foc", "Alive_Foc",
                           "Foc_ID", "Sim_No"))

##################### Older siblings
dat_OS <- kin_df %>% dplyr::filter(Kin == "Older siblings")
dat_OS$Alive <- as.numeric(dat_OS$Kin_Alive)

## Expectations
df_mat_os <- df_os_full %>%
  mutate(X2 = prob_sibs * numbers) %>%
  group_by(focal_age) %>%
  summarise(mean_sibs = sum(X2)) %>%
  ungroup()
df_sim_os <- dat_OS %>%
  dplyr::group_by(Sim_No, Age_Foc, Foc_ID) %>%
  dplyr::summarise(alive = sum(Alive)) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(Age_Foc)%>%
  dplyr::summarise(alive = mean(alive))
df_sim_os %>% rename(focal_age = Age_Foc, mean_sibs = alive) %>%
  ggplot(aes(x = focal_age, y = mean_sibs)) +
  geom_point() +
  geom_line(data = df_mat_os, aes(y = mean_sibs), color = "blue") +
  ylim(c(0,1.2)) + ggtitle("Simulation dots vs model blue: Older sisters + brothers, Foc born 2000")

### Numbers
dat_OS %>% head()
sim_df_OS3 <- dat_OS %>%
  dplyr::filter(Alive_Foc == 1) %>%
  dplyr::group_by(Foc_ID, Age_Foc, Sim_No) %>%
  dplyr::summarise(number = sum(Alive, na.rm = TRUE), .groups = "drop") %>%
  dplyr::count(Age_Foc, number, name = "rel_number") %>%
  dplyr::arrange(Age_Foc, number) %>%
  dplyr::group_by(Age_Foc) %>%
  dplyr::mutate(
    prob        = rel_number / sum(rel_number),
    cum_p       = cumsum(prob),
    expectation = sum(number * prob),
    s2          = sum(number^2 * prob),
    s3          = sum(number^3 * prob),
    variance    = s2 - expectation^2,
    m3          = s3 + 2 * expectation^3 - 3 * expectation * s2,
    skew        = ifelse(variance > 0, m3 / (variance^1.5), NA_real_),
    number_q95  = number[which(cum_p >= 0.95)[1]],
    number_q05  = number[which(cum_p >= 0.05)[1]]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    age_Focal   = Age_Foc,
    expectation = expectation,
    variance    = variance,
    skew        = skew,
    number_q95  = number_q95,
    number_q05  = number_q05,
    number      = number,
    prob        = prob,
    kin         = "Older siblings",
    method      = "Microsimulation"
  )

mat_df_OS1 <- df_os_full %>%
  dplyr::mutate(
    X  = numbers * prob_sibs,
    X2 = numbers^2 * prob_sibs,
    X3 = numbers^3 * prob_sibs
  ) %>%
  dplyr::arrange(focal_age, numbers) %>%
  dplyr::group_by(focal_age) %>%
  dplyr::mutate(
    expectation = sum(X),
    s2          = sum(X2),
    variance    = s2 - expectation^2,
    s3          = sum(X3),
    m3          = s3 + 2 * expectation^3 - 3 * expectation * s2,
    skew        = ifelse(variance > 0, m3 / (variance^1.5), NA_real_),
    cum_p       = cumsum(prob_sibs),
    number_q95  = numbers[which(cum_p >= 0.95)[1]],
    number_q05  = numbers[which(cum_p >= 0.05)[1]]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    age_Focal   = focal_age,
    expectation = expectation,
    variance    = variance,
    skew        = skew,
    number_q95  = number_q95,
    number_q05  = number_q05,
    number      = numbers,
    prob        = prob_sibs,
    kin         = "Older siblings",
    method      = "PMF model"
  )
OS_comp_df <- rbind(sim_df_OS3,mat_df_OS1)
OS_comp_df %>% filter(number < 8) %>% mutate(number = factor(number)) %>%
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

################## Younger siblings ##########################
dat_YS <- kin_df %>% dplyr::filter(Kin == "Younger siblings")
dat_YS$Alive <- as.numeric(dat_YS$Kin_Alive)

### Expectations
df_mat_ys <- df_ys_full %>%
  mutate(X2 = prob_sibs * numbers) %>%
  group_by(focal_age) %>%
  summarise(mean_sibs = sum(X2)) %>%
  ungroup()
df_sim_ys <- dat_YS %>%
  dplyr::group_by(Sim_No, Age_Foc, Foc_ID) %>%
  dplyr::summarise(alive = sum(Alive)) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(Age_Foc) %>%
  dplyr::summarise(alive = mean(alive))
df_sim_ys %>% rename(focal_age = Age_Foc, mean_sibs = alive) %>%
  ggplot(aes(x = focal_age, y = mean_sibs)) +
  geom_point() +
  geom_line(data = df_mat_ys, aes(y = mean_sibs), color = "blue") +
  ylim(c(0,1.2)) + ggtitle("Simulation dots vs model blue: Younegr sisters + brothers, Foc born 2000")

### Numbers
sim_df_YS3 <- dat_YS %>%
  dplyr::filter(Alive_Foc == 1) %>%
  dplyr::group_by(Foc_ID, Age_Foc, Sim_No) %>%
  dplyr::summarise(number = sum(Alive, na.rm = TRUE), .groups = "drop") %>%
  dplyr::count(Age_Foc, number, name = "rel_number") %>%
  dplyr::arrange(Age_Foc, number) %>%
  dplyr::group_by(Age_Foc) %>%
  dplyr::mutate(
    prob        = rel_number / sum(rel_number),
    cum_p       = cumsum(prob),
    expectation = sum(number * prob),
    s2          = sum(number^2 * prob),
    s3          = sum(number^3 * prob),
    variance    = s2 - expectation^2,
    m3          = s3 + 2 * expectation^3 - 3 * expectation * s2,
    skew        = ifelse(variance > 0, m3 / (variance^1.5), NA_real_),
    number_q95  = number[which(cum_p >= 0.95)[1]],
    number_q05  = number[which(cum_p >= 0.05)[1]]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    age_Focal   = Age_Foc,
    expectation = expectation,
    variance    = variance,
    skew        = skew,
    number_q95  = number_q95,
    number_q05  = number_q05,
    number      = number,
    prob        = prob,
    kin         = "Younger siblings",
    method      = "Microsimulation"
  )
mat_df_YS1 <- df_ys_full %>%
  dplyr::mutate(
    X  = numbers * prob_sibs,
    X2 = numbers^2 * prob_sibs,
    X3 = numbers^3 * prob_sibs
  ) %>%
  dplyr::arrange(focal_age, numbers) %>%
  dplyr::group_by(focal_age) %>%
  dplyr::mutate(
    expectation = sum(X),
    s2          = sum(X2),
    variance    = s2 - expectation^2,
    s3          = sum(X3),
    m3          = s3 + 2 * expectation^3 - 3 * expectation * s2,
    skew        = ifelse(variance > 0, m3 / (variance^1.5), NA_real_),
    cum_p       = cumsum(prob_sibs),
    number_q95  = numbers[which(cum_p >= 0.95)[1]],
    number_q05  = numbers[which(cum_p >= 0.05)[1]]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::transmute(
    age_Focal   = focal_age,
    expectation = expectation,
    variance    = variance,
    skew        = skew,
    number_q95  = number_q95,
    number_q05  = number_q05,
    number      = numbers,
    prob        = prob_sibs,
    kin         = "Younger siblings",
    method      = "PMF model"
  )

YS_comp_df <- rbind(sim_df_YS3, mat_df_YS1)
YS_comp_df %>% filter(number < 8, age_Focal > 0) %>% mutate(number = factor(number)) %>%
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
        legend.title = element_text(size = 14)) +
  theme(strip.text = element_text(size = 14)) +
  guides(colour = guide_legend(nrow = 1,order = 1),
         shape = guide_legend(order = 3),
         linetype = guide_legend(order = 2)) +
  ylim(c(0,1))

### Plot both

com_plt <- rbind(YS_comp_df %>% filter(age_Focal>0), OS_comp_df) %>%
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

ggsave("Results/Figures/Sim_sibs.png", com_plt, width = 10, height = 6)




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

df_os_full <- data.frame()
df_os_full <-   foreach(age_focal = 0 : 70,
                        .combine = "rbind") %dopar% {

    year <- as.numeric(2000) + age_focal
    year_ch <- as.character(year)

    osibs <- os_PMF_optimised(age_focal,
                                (age_focal+1):min(100,(age_focal+mother_fertile_range_max+1)),
                                mort_female_1938_2070,
                                mort_male_1938_2070,
                                fert_female_1938_2070,
                                fert_male_1938_2070,
                                10,
                                0.51,
                                year_ch,
                                combined_sex = TRUE)
    osibs <- osibs[,1]

    data.frame(
      numbers = seq(0, 9),
      prob_sibs = osibs,
      focal_age = age_focal,
      cohort = 2000,
      period = year_ch
    )
  }

df_ys_full <- data.frame()
df_ys_full <-   foreach(age_focal = 0 : 70,
                        .combine = "rbind") %dopar% {

                          year <- as.numeric(2000) + age_focal
                          year_ch <- as.character(year)

                          if(age_focal == 0){ysibs <- c(1, rep(0, 9))}
                          if(age_focal > 0){
                          ysibs <- ys_PMF_optimised_IND(age_focal,
                                                    max(0,(age_focal-mother_fertile_range_max-1)):(age_focal-1),
                                                    mort_female_1938_2070,
                                                    mort_male_1938_2070,
                                                    fert_female_1938_2070,
                                                    fert_male_1938_2070,
                                                    10,
                                                    0.51,
                                                    year_ch,
                                                    combined_sex = TRUE)
                          ysibs <- ysibs[,1]}

                          data.frame(
                            numbers = seq(0, 9),
                            prob_sibs = ysibs,
                            focal_age = age_focal,
                            cohort = 2000,
                            period = year_ch
                          )
                        }


