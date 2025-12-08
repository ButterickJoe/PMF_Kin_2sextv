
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

df_offs <- data.frame()
for(cohort in c( "1940" , "1960" , "1980" , "2000") ){
  for(age_focal in 0 : min(99, 2070 - as.numeric(cohort)) ){

    year <- as.numeric(cohort) + age_focal
    year_ch <- as.character(year)

    if(age_focal == 0){
      offs <- rep(c(1, rep(0, 6)), 2)
    }
    else{
    offs <- offs_PMF(age_focal,
                               0:max(0,(age_focal-11)),
                               mort_female_1938_2070,
                               mort_male_1938_2070,
                               fert_female_1938_2070,
                               fert_male_1938_2070,
                               7,
                               0.51,
                               year_ch,
                               "Female",
                               combined_sex = FALSE)}

    df_offs <- rbind(df_offs, data.frame(
      numbers = seq(0, 6),
      prob_dau = offs[1:7],
      prob_son = offs[8:14],
      focal_age = age_focal,
      cohort = cohort
    ))
  }
}
saveRDS(df_offs, "Results/Offs_F0_99_coh_1940_2000.Rds")
# Stop the cluster
stopCluster(cl)
stopImplicitCluster()

df_offs %>% head()

df_offs <- readr::read_rds("Results/Offs_F0_99_coh_1940_2000.Rds")
df_offs %>% head()

df_offs$cohort <- as.numeric(df_offs$cohort)
df_offs$focal_age <- as.numeric(df_offs$focal_age)

df_offs <- df_offs %>%
  reshape2::melt(id = c("numbers","cohort","focal_age")) %>%
  dplyr::mutate(prob = value,
                sex = variable)

df_offs %>% head()


f_labs <- c("prob_dau" = "Daughters",
            "prob_son" = "Sons")


oplt <- df_offs %>% filter(numbers < 4) %>%
  ggplot(aes(x = focal_age, y = prob, color = factor(numbers))) +
  facet_wrap(~sex, labeller = as_labeller(f_labs)) + geom_line(aes(linetype = factor(cohort))) + theme_bw() +
  labs(y = "Probability",
       x = "Age of Focal",
       color = "Number",
       linetype = "Cohort") + theme_bw() +
  theme(legend.position = "top",
        strip.text = element_text(size = 13),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 13),
        axis.title.y = element_text(size = 13),
        text = element_text(size = 12))

oplt
ggsave(paste0(fig_path, "/OFFs_PC.png"), oplt, width = 10, height = 6)

df_offs %>% filter(focal_age == 50)
