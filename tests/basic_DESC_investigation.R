

offs_PMF(30,5,mv1,mv2,fv1,fv2,7,0.55,"2000","Female")

year_series <- seq(1950,2020)
#year_series <- seq(2000,2001)
year_series_ch <- as.character(year_series)


df_offs <- data.frame()
for(year in year_series_ch){
  for(age_focal in 1:50){

    offs_list <- list()
    for(off_age in (0 : max(0,(age_focal-12)))){
      offs_list[[(1+length(offs_list))]] <-
        offs_PMF(age_focal, off_age, mv1, mv2, fv1, fv2, 7, 0.55, year, "Female")
    }
    dau <- lapply(1:length(offs_list), function(x){dau <- offs_list[[x]][1:7]})
    pmf_dau <- convoluion_nth(length(dau), dau)
    son <- lapply(1:length(offs_list), function(x){son <- offs_list[[x]][8:14]})
    pmf_son <- convoluion_nth(length(son), son)

    temp <- data.frame(numbers = seq(0,6),
                       prob_dau = pmf_dau,
                       prob_son = pmf_son,
                       focal_age = age_focal,
                       period = year)

    df_offs <- rbind(df_offs, temp)
  }
}

df_of <- df_offs

df_of$period <- as.numeric(df_of$period)
df_of$focal_age <- as.numeric(df_of$focal_age)
df_of <- df_of %>%
  reshape2::melt(id = c("numbers","period","focal_age")) %>%
  mutate(prob = value,
         sex = variable)


df_of$period %>% unique()

f_labs <- c("prob_dau" = "Daughters",
            "prob_son" = "Sons")

df_of %>% filter(period %in% c(1950, 2000)) %>%
  ggplot(aes(x = focal_age, y = prob, color = as.factor(numbers))) +
  facet_wrap(~sex, scales = "free", labeller = as_labeller(f_labs))+
  geom_line(aes(linetype = as.factor(period))) + theme_minimal() +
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
