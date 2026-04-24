library(metafor)
library(tidybayes)
library (dplyr)
library (brms)
library(knitr)
library(kableExtra)
library(metafor)
library(scales)
library(lme4)
library(tidyverse)
data <- read.csv("ligno_yeast.csv")
View (data)
#random effects model 
ma_out <- rma(data = data, yi = Mean, sei = SE, slab = data$Study)
summary(ma_out)
#bayesian model fitting
brm_out <- brms::brm(
  Mean | se(SE) ~ 1 + (1 | Study), 
  data = data, 
  cores = 4,
  chains = 1,
  file = "metaanalysismodel1"
)
View(brm_out)
hypothesis(brm_out, "Intercept > 0.2")

p<-posterior_summary(brm_out)
write.csv(p, "posterior_summary_yeast.csv")
# Study-specific effects are deviations + average
out_r <- brm_out %>%
  spread_draws(r_Study[Study], b_Intercept) %>% 
  mutate(b_Intercept = r_Study + b_Intercept) 
# Average effect
out_f <- spread_draws(brm_out, b_Intercept) %>% 
  mutate(Study = "Average")
# Combine average and study-specific effects' data frames
out_all <- bind_rows(out_r, out_f) %>% 
  ungroup() %>%
  # Ensure that Average effect is on the bottom of the forest plot
  mutate(Study = fct_relevel(Study, "Average")) %>% 
  # tidybayes garbles names so fix here
  mutate(Study = str_replace_all(Study, "\\.", " "))
# Data frame of summary numbers
out_all_sum <- group_by(out_all, Study) %>% 
  mean_qi(b_Intercept)
# Draw plot
forest<-out_all %>%   
  ggplot(aes(b_Intercept, Study)) +
  # Zero!
  geom_vline(xintercept = 0, size = .25, lty = 2) +
  stat_halfeye(.width = c(.8, .95), fill = "dodgerblue") +
  # Add text labels
  geom_text(
    data = mutate_if(out_all_sum, is.numeric, round, 2),
    aes(label = str_glue("{b_Intercept} [{.lower}, {.upper}]"), x = 0.75),
    hjust = "inward"
  ) +
  # Observed as empty points
  geom_point(
    data = data %>% mutate(Study = str_replace_all(Study, "\\.", " ")), 
    aes(x=Mean), position = position_nudge(y = -.2), shape = 1 
  )


# Draw posterior samples for the average effect (Intercept)
draws_mu <- brm_out %>%
  spread_draws(b_Intercept)

# Plot histogram
average_effect<-ggplot(draws_mu, aes(x = b_Intercept)) +
  geom_histogram(bins = 60, fill = "#2c7fb8", color = "white", alpha = 0.8) +
  labs(
    title = "Posterior Distribution of Average Effect Size (μ)",
    x = "Average Effect Size (μ)",
    y = "Frequency"
  ) +
  theme_minimal()
# Draw posterior samples for between-study SD (heterogeneity)
draws_tau <- brm_out %>%
  spread_draws(sd_Study__Intercept)

# Plot histogram
posterior<-ggplot(draws_tau, aes(x = sd_Study__Intercept)) +
  geom_histogram(bins = 60, fill = "#f03b20", color = "white", alpha = 0.8) +
  labs(
    title = "Posterior Distribution of Between-Study Variability (τ)",
    x = "Between-Study SD (τ)",
    y = "Frequency"
  ) +
  theme_minimal()

joint_draws <- brm_out %>%
  spread_draws(b_Intercept, sd_Study__Intercept)
hexbin<-ggplot(joint_draws, aes(x = b_Intercept, y = sd_Study__Intercept)) +
  geom_bin2d(bins = 50) +
  scale_fill_viridis_c(option = "C", name = "Sample Count") +
  stat_ellipse(type = "norm", level = 0.5, color = "white", linetype = "dashed", size = 1) +  # 50% credible ellipse
  stat_ellipse(type = "norm", level = 0.95, color = "black", linetype = "solid", size = 1) +  # 95% credible ellipse
  labs(
    title = "Joint Posterior Distribution of Average Effect (μ) and Heterogeneity (τ)",
    x = "Average Effect Size (μ)",
    y = "Between-Study SD (τ)"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right")
ggsave("hexbin.tiff", hexbin,
       width = 6, height = 5,
       dpi = 600, compression = "lzw")


ggsave("posterior.tiff", posterior,
       width = 6, height = 5,
       dpi = 600, compression = "lzw")


ggsave("average_effect.tiff", average_effect,
       width = 6, height = 5,
       dpi = 600, compression = "lzw")
ggsave("forest.tiff", forest,
       width = 12, height = 12,
       dpi = 600, compression = "lzw")

# Yeast-level mean yield
yeast_yield <- data %>%
  group_by(Yeast) %>%
  summarise(
    MeanEthanolYield = mean(Mean, na.rm = TRUE),
    .groups = "drop"
  )

# K-means clustering
set.seed(123)
k <- min(5, nrow(yeast_yield))
km <- kmeans(scale(yeast_yield$MeanEthanolYield), centers = k)

yeast_yield$Cluster <- factor(km$cluster)

# Plot
cluster<- ggplot(
  yeast_yield,
  aes(
    x = MeanEthanolYield,
    y = fct_reorder(Yeast, MeanEthanolYield),
    color = Cluster
  )
) +
  geom_point(size = 4) +
  geom_vline(
    xintercept = tapply(yeast_yield$MeanEthanolYield,
                        yeast_yield$Cluster, mean),
    linetype = "dashed",
    alpha = 0.5
  ) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Clustering of Yeast Strains Based on Mean Ethanol Yield",
    x = "Mean Ethanol Yield",
    y = "Yeast Strain",
    color = "Cluster"
  )
ggsave("cluster.tiff", cluster,
       width = 15, height = 12,
       dpi = 600, compression = "lzw")





