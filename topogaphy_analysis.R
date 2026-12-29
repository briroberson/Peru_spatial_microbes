# Examining effect of topographic variables on lat / ref microbial communities 

# Covariate data used here comes from the dsm_topo_variables script


# Setup -------------------------------------------------------------------

library(AICcmodavg)
library(patchwork)
library(emmeans)

# Run diversity_calculations script first to get working microbe diversity objects:
source("diversity_calculations.R")

#theme for plots
theme<-theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
             axis.title.y = element_text(face="bold", size = 18, margin = margin(r = 10)), 
             axis.text.x = element_text(size = 16),
             axis.text.y = element_text(size = 16),
             axis.title.x = element_text(size = 18, face = "bold",color = "black"),
             plot.margin = unit(c(0.1,0.1,0,0.1),"cm") ,
             strip.text = element_text(face = "bold", size = 16))

# setup 2 -------------------------------------------------------------------

# read in and process topo data 

topo_15m <- 
  read_csv("latrine_topo_means_15m.csv") %>%
  filter(
    str_starts(
      LATRINEID, "L23"
    )
  ) %>%
  mutate(
    LATRINEID = 
      str_replace(
        LATRINEID,
        "^L23\\s*",
        "L"
      )
  ) %>%
  rename(
    latrine = LATRINEID,
    slope_15 = slope,
    cos_aspect_15 = cos_aspect,
    solar_15 = solar_insolance,
    tpi = dsm_in_buffers_tpi20
  ) %>%
  dplyr::select(-'...1')

# create binary flow connection variable 
topo_15m <- 
  topo_15m %>%
  group_by(flow_id) %>%
  mutate(flow_con = as.integer(n() > 1)) %>%
  ungroup()

topo_15m$flow_con <- as.factor(topo_15m$flow_con)

# for 20m: (not currently in repository) 
topo_20m <- 
  read_csv("latrine_topo_means_20m.csv") %>%
  filter(
    str_starts(
      LATRINEID, "L23"
    )
  ) %>%
  mutate(
    LATRINEID = 
      str_replace(
        LATRINEID,
        "^L23\\s*",
        "L"
      )
  ) %>%
  rename(
    latrine = LATRINEID,
    slope_20 = slope,
    cos_aspect_20 = cos_aspect,
    solar_20 = solar_insolance
  ) %>%
  dplyr::select(-'...1')

# join topo data to metadata 

metadata_wet_topo_16s <- metadata_wet_16s %>%
  left_join(topo_15m, by = "latrine")

metadata_wet_topo_18s <- metadata_wet_18s %>%
  left_join(topo_15m, by = "latrine")

metadata_RGMD_topo_16s <- metadata_RGMD_16s %>%
  left_join(topo_15m, by = "latrine")

metadata_RGMD_topo_18s <- metadata_RGMD_18s %>%
  left_join(topo_15m, by = "latrine")

# initial vizualization ---------------------------------------------------

# 15 vs 20m buffers

topo_plot <- metadata_wet_topo_16s %>%
  distinct(
    latrine,
    slope_15, slope_20,
    cos_aspect_15, cos_aspect_20,
    solar_15, solar_20
  ) %>%
  pivot_longer(
    cols = -latrine,
    names_to = c("variable", "buffer"),
    names_pattern = "(slope|cos_aspect|solar)_(15|20)",
    values_to = "value"
  ) %>%
  mutate(
    variable = dplyr::recode(
      variable,
      slope = "Slope (degrees)",
      cos_aspect = "Northness (cosine aspect)",
      solar = "Solar insolation"
    ),
    buffer = factor(buffer, levels = c("15", "20"),
                    labels = c("15 m", "20 m"))
  )

ggplot(
  topo_plot,
  aes(x = latrine, y = value, color = buffer)
) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 2.5
  ) +
  facet_wrap(~ variable, scales = "free_y", ncol = 1) +
  labs(
    x = "Latrine",
    y = NULL,
    color = "Buffer size"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 90, hjust = 1, vjust = 0.5
    ),
    strip.text = element_text(face = "bold")
  ) + 
  theme


# Richness models ---------------------------------------------------------

# there is only data for rgm, so these are all rgm samples only 

# Scale variables for models
metadata_wet_topo_16s <- 
  metadata_wet_topo_16s %>%
  mutate(
    slope_15_z = as.numeric(scale(slope_15)),
    cos_aspect_15_z = as.numeric(scale(cos_aspect_15)),
    sin_aspect_15_z = as.numeric(scale(sn_aspect)),
    solar_15_z = as.numeric(scale(solar_15)), 
    tpi_z = as.numeric(scale(tpi))
  ) %>%
  filter(soilAge != "lia")
  

metadata_wet_topo_18s <- 
  metadata_wet_topo_18s %>%
  mutate(
    slope_15_z = as.numeric(scale(slope_15)),
    cos_aspect_15_z = as.numeric(scale(cos_aspect_15)),
    sin_aspect_15_z = as.numeric(scale(sn_aspect)),
    solar_15_z = as.numeric(scale(solar_15)), 
    tpi_z = as.numeric(scale(tpi))
  ) %>%
  filter(soilAge != "lia")

metadata_RGMD_topo_16s <- 
  metadata_RGMD_topo_16s %>%
  mutate(
    slope_15_z = as.numeric(scale(slope_15)),
    cos_aspect_15_z = as.numeric(scale(cos_aspect_15)),
    sin_aspect_15_z = as.numeric(scale(sn_aspect)),
    solar_15_z = as.numeric(scale(solar_15)), 
    tpi_z = as.numeric(scale(tpi))
  )
metadata_RGMD_topo_18s <- 
  metadata_RGMD_topo_18s %>%
  mutate(
    slope_15_z = as.numeric(scale(slope_15)),
    cos_aspect_15_z = as.numeric(scale(cos_aspect_15)),
    sin_aspect_15_z = as.numeric(scale(sn_aspect)),
    solar_15_z = as.numeric(scale(solar_15)), 
    tpi_z = as.numeric(scale(tpi))
  )




# evaluate correlation ----------------------------------------------------
topo_cor <- metadata_wet_topo_16s %>%
  dplyr::select(
    slope_15_z,
    cos_aspect_15_z,
    sin_aspect_15_z,
    solar_15_z,
    tpi_z
  ) %>%
  cor(use = "complete.obs")

round(topo_cor, 2)



# Model evaluation 16s wet season --------------------------------------------------------

# null model: 
tm16s_1 <- lmer(Observed ~ 1 + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)

# single predictor models: 
tm16s_2 <- lmer(Observed ~ treatment + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_3 <- lmer(Observed ~ slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_4 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_5 <- lmer(Observed ~ solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_6 <- lmer(Observed ~ tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)

# additive treatment + predictor models: 
tm16s_7 <- lmer(Observed ~ treatment + slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_8 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_9 <- lmer(Observed ~ treatment + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_10 <- lmer(Observed ~ treatment + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)

# multiple topo predictors without treatment: 
tm16s_11 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_12 <- lmer(Observed ~ slope_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_13 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_14 <- lmer(Observed ~ slope_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_15 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_16 <- lmer(Observed ~ solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_17 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_18 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)

# multiple topo predictors with treatment: 
tm16s_19 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_20 <- lmer(Observed ~ treatment + slope_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_21 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_22 <- lmer(Observed ~ treatment + slope_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_23 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_24 <- lmer(Observed ~ treatment + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_25 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_26 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)

# treatment * topo interactions: 
tm16s_27 <- lmer(Observed ~ treatment * slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_28 <- lmer(Observed ~ treatment * (cos_aspect_15_z + sin_aspect_15_z) + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_29 <- lmer(Observed ~ treatment * solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)
tm16s_30 <- lmer(Observed ~ treatment * tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)

# all interactions: 
tm16s_31 <- lmer(Observed ~ treatment * (slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z) + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s, REML = FALSE)

tm_16s_all <- list(
  tm16s_1 = tm16s_1,
  tm16s_2 = tm16s_2,
  tm16s_3 = tm16s_3,
  tm16s_4 = tm16s_4,
  tm16s_5 = tm16s_5,
  tm16s_6 = tm16s_6,
  tm16s_7 = tm16s_7,
  tm16s_8 = tm16s_8,
  tm16s_9 = tm16s_9,
  tm16s_10 = tm16s_10,
  tm16s_11 = tm16s_11,
  tm16s_12 = tm16s_12,
  tm16s_13 = tm16s_13,
  tm16s_14 = tm16s_14,
  tm16s_15 = tm16s_15,
  tm16s_16 = tm16s_16,
  tm16s_17 = tm16s_17,
  tm16s_18 = tm16s_18,
  tm16s_19 = tm16s_19,
  tm16s_20 = tm16s_20,
  tm16s_21 = tm16s_21,
  tm16s_22 = tm16s_22,
  tm16s_23 = tm16s_23,
  tm16s_24 = tm16s_24,
  tm16s_25 = tm16s_25,
  tm16s_26 = tm16s_26,
  tm16s_27 = tm16s_27,
  tm16s_28 = tm16s_28,
  tm16s_29 = tm16s_29,
  tm16s_30 = tm16s_30,
  tm16s_31 = tm16s_31
)

# AICc model comparison
aictab(cand.set = tm_16s_all, sort = TRUE)

# model with treament * aspect interaction best, evaluate significance of these predictors: 
anova(tm16s_2, tm16s_8) # aspect improves fit
anova(tm16s_8, tm16s_28) # interaction improves fit 
anova(tm16s_1, tm16s_4) # aspect alone improves fit

# best model: 
summary(tm16s_28)
Anova(tm16s_28)

# post-hoc emtrends: 

# for elevation
emtrends(m_wet_rich_RGM, 
         pairwise ~ treatment, 
         var = "elevation_sc")

emtrends(tm16s_28, 
         pairwise ~ treatment, 
         var = "sin_aspect_15_z")


# dataviz: 

# Slope
p1 <- ggplot(metadata_wet_topo_16s, aes(x=slope_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Slope", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Cosine aspect
p2 <- ggplot(metadata_wet_topo_16s, aes(x=cos_aspect_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Cosine aspect", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Sine aspect
p3 <- ggplot(metadata_wet_topo_16s, aes(x=sn_aspect, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Sine aspect", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Solar radiation
p4 <- ggplot(metadata_wet_topo_16s, aes(x=solar_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Solar radiation", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))

p5 <- ggplot(metadata_wet_topo_16s, aes(x=tpi, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "TPI", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Combine plots
topo_plot <- p1 + p2 + p3 + p4 + p5 + 
  plot_annotation(
    title = "16S Wet Season",
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

topo_plot
# 1800 x 1200


# Model evaluation 18s wet season --------------------------------------------------------

# null model: 
tm18s_1 <- lmer(Observed ~ 1 + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)

# single predictor models: 
tm18s_2 <- lmer(Observed ~ treatment + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_3 <- lmer(Observed ~ slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_4 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_5 <- lmer(Observed ~ solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_6 <- lmer(Observed ~ tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)

# additive treatment + predictor models: 
tm18s_7 <- lmer(Observed ~ treatment + slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_8 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_9 <- lmer(Observed ~ treatment + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_10 <- lmer(Observed ~ treatment + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)

# multiple topo predictors without treatment: 
tm18s_11 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_12 <- lmer(Observed ~ slope_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_13 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_14 <- lmer(Observed ~ slope_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_15 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_16 <- lmer(Observed ~ solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_17 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_18 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)

# multiple topo predictors with treatment: 
tm18s_19 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_20 <- lmer(Observed ~ treatment + slope_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_21 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_22 <- lmer(Observed ~ treatment + slope_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_23 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_24 <- lmer(Observed ~ treatment + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_25 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_26 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)

# treatment * topo interactions: 
tm18s_27 <- lmer(Observed ~ treatment * slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_28 <- lmer(Observed ~ treatment * (cos_aspect_15_z + sin_aspect_15_z) + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_29 <- lmer(Observed ~ treatment * solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)
tm18s_30 <- lmer(Observed ~ treatment * tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)

# all interactions: 
tm18s_31 <- lmer(Observed ~ treatment * (slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z) + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s, REML = FALSE)

tm_18s_all <- list(
  tm18s_1 = tm18s_1,
  tm18s_2 = tm18s_2,
  tm18s_3 = tm18s_3,
  tm18s_4 = tm18s_4,
  tm18s_5 = tm18s_5,
  tm18s_6 = tm18s_6,
  tm18s_7 = tm18s_7,
  tm18s_8 = tm18s_8,
  tm18s_9 = tm18s_9,
  tm18s_10 = tm18s_10,
  tm18s_11 = tm18s_11,
  tm18s_12 = tm18s_12,
  tm18s_13 = tm18s_13,
  tm18s_14 = tm18s_14,
  tm18s_15 = tm18s_15,
  tm18s_16 = tm18s_16,
  tm18s_17 = tm18s_17,
  tm18s_18 = tm18s_18,
  tm18s_19 = tm18s_19,
  tm18s_20 = tm18s_20,
  tm18s_21 = tm18s_21,
  tm18s_22 = tm18s_22,
  tm18s_23 = tm18s_23,
  tm18s_24 = tm18s_24,
  tm18s_25 = tm18s_25,
  tm18s_26 = tm18s_26,
  tm18s_27 = tm18s_27,
  tm18s_28 = tm18s_28,
  tm18s_29 = tm18s_29,
  tm18s_30 = tm18s_30,
  tm18s_31 = tm18s_31
)

# AICc model comparison
aictab(cand.set = tm_18s_all, sort = TRUE)


# model with treament * aspect interaction best, evaluate significance of these predictors: 
anova(tm18s_2, tm18s_8) # aspect improves fit
anova(tm18s_8, tm18s_28) # interaction improves fit 
anova(tm18s_1, tm18s_4) # aspect alone improves fit

# best model: 
summary(tm18s_28)
Anova(tm18s_28)

# post-hoc: 
emtrends(tm18s_28, 
         pairwise ~ treatment, 
         var = "sin_aspect_15_z")

# dataviz: 

# Slope
p1 <- ggplot(metadata_wet_topo_18s, aes(x=slope_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Slope", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Cosine aspect
p2 <- ggplot(metadata_wet_topo_18s, aes(x=cos_aspect_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Cosine aspect", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Sine aspect
p3 <- ggplot(metadata_wet_topo_18s, aes(x=sn_aspect, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Sine aspect", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Solar radiation
p4 <- ggplot(metadata_wet_topo_18s, aes(x=solar_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Solar radiation", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


p5 <- ggplot(metadata_wet_topo_18s, aes(x=tpi, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "TPI", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Combine plots
topo_plot <- p1 + p2 + p3 + p4 + p5 + 
  plot_annotation(
    title = "18S Wet Season",
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

topo_plot


# Model evaluation 16s dry season --------------------------------------------------------

# null model: 
Dtm16s_1 <- lmer(Observed ~ 1 + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)

# single predictor models: 
Dtm16s_2 <- lmer(Observed ~ treatment + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_3 <- lmer(Observed ~ slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_4 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_5 <- lmer(Observed ~ solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_6 <- lmer(Observed ~ tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)

# additive treatment + predictor models: 
Dtm16s_7 <- lmer(Observed ~ treatment + slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_8 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_9 <- lmer(Observed ~ treatment + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_10 <- lmer(Observed ~ treatment + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)

# multiple topo predictors without treatment: 
Dtm16s_11 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_12 <- lmer(Observed ~ slope_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_13 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_14 <- lmer(Observed ~ slope_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_15 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_16 <- lmer(Observed ~ solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_17 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_18 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)

# multiple topo predictors with treatment: 
Dtm16s_19 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_20 <- lmer(Observed ~ treatment + slope_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_21 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_22 <- lmer(Observed ~ treatment + slope_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_23 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_24 <- lmer(Observed ~ treatment + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_25 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_26 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)

# treatment * topo interactions: 
Dtm16s_27 <- lmer(Observed ~ treatment * slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_28 <- lmer(Observed ~ treatment * (cos_aspect_15_z + sin_aspect_15_z) + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_29 <- lmer(Observed ~ treatment * solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)
Dtm16s_30 <- lmer(Observed ~ treatment * tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)

# all interactions: 
Dtm16s_31 <- lmer(Observed ~ treatment * (slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z) + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s, REML = FALSE)

Dtm_16s_all <- list(
  Dtm16s_1 = Dtm16s_1,
  Dtm16s_2 = Dtm16s_2,
  Dtm16s_3 = Dtm16s_3,
  Dtm16s_4 = Dtm16s_4,
  Dtm16s_5 = Dtm16s_5,
  Dtm16s_6 = Dtm16s_6,
  Dtm16s_7 = Dtm16s_7,
  Dtm16s_8 = Dtm16s_8,
  Dtm16s_9 = Dtm16s_9,
  Dtm16s_10 = Dtm16s_10,
  Dtm16s_11 = Dtm16s_11,
  Dtm16s_12 = Dtm16s_12,
  Dtm16s_13 = Dtm16s_13,
  Dtm16s_14 = Dtm16s_14,
  Dtm16s_15 = Dtm16s_15,
  Dtm16s_16 = Dtm16s_16,
  Dtm16s_17 = Dtm16s_17,
  Dtm16s_18 = Dtm16s_18,
  Dtm16s_19 = Dtm16s_19,
  Dtm16s_20 = Dtm16s_20,
  Dtm16s_21 = Dtm16s_21,
  Dtm16s_22 = Dtm16s_22,
  Dtm16s_23 = Dtm16s_23,
  Dtm16s_24 = Dtm16s_24,
  Dtm16s_25 = Dtm16s_25,
  Dtm16s_26 = Dtm16s_26,
  Dtm16s_27 = Dtm16s_27,
  Dtm16s_28 = Dtm16s_28,
  Dtm16s_29 = Dtm16s_29,
  Dtm16s_30 = Dtm16s_30,
  Dtm16s_31 = Dtm16s_31
)

# AICc model comparison
aictab(cand.set = Dtm_16s_all, sort = TRUE)

# evaluate significance of predictors: 
anova(Dtm16s_2, Dtm16s_3) # slope
anova(Dtm16s_2, Dtm16s_4) # aspect
anova(Dtm16s_2, Dtm16s_5) # solar

# all additive model: 
summary(Dtm16s_16)
Anova(Dtm16s_16)

# dataviz: 

# Slope
p1 <- ggplot(metadata_RGMD_topo_16s, aes(x=slope_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Slope", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Cosine aspect
p2 <- ggplot(metadata_RGMD_topo_16s, aes(x=cos_aspect_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Cosine aspect", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Sine aspect
p3 <- ggplot(metadata_RGMD_topo_16s, aes(x=sn_aspect, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Sine aspect", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Solar radiation
p4 <- ggplot(metadata_RGMD_topo_16s, aes(x=solar_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Solar radiation", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


p5 <- ggplot(metadata_RGMD_topo_16s, aes(x=tpi, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "TPI", y = "Prokaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Combine plots
topo_plot <- p1 + p2 + p3 + p4 + p5 + 
  plot_annotation(
    title = "16S Dry Season",
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

topo_plot



# Model evaluation 18s wet season --------------------------------------------------------

# null model: 
Dtm18s_1 <- lmer(Observed ~ 1 + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)

# single predictor models: 
Dtm18s_2 <- lmer(Observed ~ treatment + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_3 <- lmer(Observed ~ slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_4 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_5 <- lmer(Observed ~ solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_6 <- lmer(Observed ~ tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)

# additive treatment + predictor models: 
Dtm18s_7 <- lmer(Observed ~ treatment + slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_8 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_9 <- lmer(Observed ~ treatment + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_10 <- lmer(Observed ~ treatment + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)

# multiple topo predictors without treatment: 
Dtm18s_11 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_12 <- lmer(Observed ~ slope_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_13 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_14 <- lmer(Observed ~ slope_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_15 <- lmer(Observed ~ cos_aspect_15_z + sin_aspect_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_16 <- lmer(Observed ~ solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_17 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_18 <- lmer(Observed ~ slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)

# multiple topo predictors with treatment: 
Dtm18s_19 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_20 <- lmer(Observed ~ treatment + slope_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_21 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_22 <- lmer(Observed ~ treatment + slope_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_23 <- lmer(Observed ~ treatment + cos_aspect_15_z + sin_aspect_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_24 <- lmer(Observed ~ treatment + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_25 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_26 <- lmer(Observed ~ treatment + slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)

# treatment * topo interactions: 
Dtm18s_27 <- lmer(Observed ~ treatment * slope_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_28 <- lmer(Observed ~ treatment * (cos_aspect_15_z + sin_aspect_15_z) + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_29 <- lmer(Observed ~ treatment * solar_15_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)
Dtm18s_30 <- lmer(Observed ~ treatment * tpi_z + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)

# all interactions: 
Dtm18s_31 <- lmer(Observed ~ treatment * (slope_15_z + cos_aspect_15_z + sin_aspect_15_z + solar_15_z + tpi_z) + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_18s, REML = FALSE)

Dtm_18s_all <- list(
  Dtm18s_1 = Dtm18s_1,
  Dtm18s_2 = Dtm18s_2,
  Dtm18s_3 = Dtm18s_3,
  Dtm18s_4 = Dtm18s_4,
  Dtm18s_5 = Dtm18s_5,
  Dtm18s_6 = Dtm18s_6,
  Dtm18s_7 = Dtm18s_7,
  Dtm18s_8 = Dtm18s_8,
  Dtm18s_9 = Dtm18s_9,
  Dtm18s_10 = Dtm18s_10,
  Dtm18s_11 = Dtm18s_11,
  Dtm18s_12 = Dtm18s_12,
  Dtm18s_13 = Dtm18s_13,
  Dtm18s_14 = Dtm18s_14,
  Dtm18s_15 = Dtm18s_15,
  Dtm18s_16 = Dtm18s_16,
  Dtm18s_17 = Dtm18s_17,
  Dtm18s_18 = Dtm18s_18,
  Dtm18s_19 = Dtm18s_19,
  Dtm18s_20 = Dtm18s_20,
  Dtm18s_21 = Dtm18s_21,
  Dtm18s_22 = Dtm18s_22,
  Dtm18s_23 = Dtm18s_23,
  Dtm18s_24 = Dtm18s_24,
  Dtm18s_25 = Dtm18s_25,
  Dtm18s_26 = Dtm18s_26,
  Dtm18s_27 = Dtm18s_27,
  Dtm18s_28 = Dtm18s_28,
  Dtm18s_29 = Dtm18s_29,
  Dtm18s_30 = Dtm18s_30,
  Dtm18s_31 = Dtm18s_31
)

# AICc model comparison
aictab(cand.set = Dtm_18s_all, sort = TRUE)


# best model: 
summary(Dtm18s_30)
Anova(Dtm18s_30)

# post-hoc: 
emtrends(Dtm18s_28, 
         pairwise ~ treatment, 
         var = "sin_aspect_15_z")

# dataviz: 

# Slope
p1 <- ggplot(metadata_RGMD_topo_18s, aes(x=slope_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Slope", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Cosine aspect
p2 <- ggplot(metadata_RGMD_topo_18s, aes(x=cos_aspect_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Cosine aspect", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Sine aspect
p3 <- ggplot(metadata_RGMD_topo_18s, aes(x=sn_aspect, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Sine aspect", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Solar radiation
p4 <- ggplot(metadata_RGMD_topo_18s, aes(x=solar_15, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "Solar radiation", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))

p5 <- ggplot(metadata_RGMD_topo_18s, aes(x=tpi, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "TPI", y = "Eukaryote richness", color = "Substrate type")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Combine plots
topo_plot <- p1 + p2 + p3 + p4 + p5 +
  plot_annotation(
    title = "18S Dry Season",
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

topo_plot



# flow  -------------------------------------------------------------------
m_wet_rich_topo_16sF <- lmer(Observed ~ flow_con + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_16s)
summary(m_wet_rich_topo_16sF)

m_wet_rich_topo_18sF <- lmer(Observed ~ flow_con + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s)
summary(m_wet_rich_topo_18sF)
Anova(m_wet_rich_topo_18sF)


m_dry_rich_topo_16sF <- lmer(Observed ~ treatment * flow_con + (1 | latrine_trt_month) + (1 | latrine), data = metadata_RGMD_topo_16s)
summary(m_dry_rich_topo_16sF)
Anova(m_dry_rich_topo_16sF) 

m_dry_rich_topo_18sF <- lmer(Observed ~ treatment * flow_con + (1 | latrine_trt_month) + (1 | latrine), data = metadata_wet_topo_18s)
summary(m_dry_rich_topo_18sF)
Anova(m_dry_rich_topo_18sF)

# Flow connection: 
ggplot(metadata_wet_topo_16s, aes(x=flow_con, y=Observed, color=treatment))+
  geom_jitter(wifth = 0.3)+
  geom_boxplot() + 
  labs(x = "Flow connection", y = "Prokaryote richness", color = "Substrate type", title = "16S Wet Season")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))


# Flow connection: 
ggplot(metadata_wet_topo_18s, aes(x=flow_con, y=Observed, color=treatment))+
  geom_jitter(width = 0.3)+
  geom_boxplot() + 
  labs(x = "Flow connection", y = "Eukaryote richness", color = "Substrate type", title = "18S Wet Season")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))

# Flow connection: 
ggplot(metadata_RGMD_topo_18s, aes(x=flow_con, y=Observed, color=treatment))+
  geom_jitter(width = 0.3)+
  geom_boxplot() + 
  labs(x = "Flow connection", y = "Eukaryote richness", color = "Substrate type", title = "18S Dry Season")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))

# Flow connection: 
ggplot(metadata_RGMD_topo_16s, aes(x=flow_con, y=Observed, color=treatment))+
  geom_jitter(width = 0.3)+
  geom_boxplot() + 
  labs(x = "Flow connection", y = "Prokaryote richness", color = "Substrate type", title = "16S Dry Season")+
  scale_color_manual(values = c(control = "cyan3", latrine = "purple3"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", colour = "black"))



# wet season presentation plots -------------------------------------------

### 16s
# 500 x 500

ggplot(metadata_wet_topo_16s, aes(x=sn_aspect, y=Observed, color=treatment))+
  geom_point()+
  geom_smooth(method='lm')+
  labs(x = "West                                                   East", y = NULL)+
  scale_color_manual(values = c(control = "#4DD7CE", latrine = "#9C6EB0"),
                     labels = c(control = "Reference", latrine = "Latrine")) +
  theme_bw() + 
  theme(strip.text = element_text(face = "bold", size = 16), 
        legend.title = element_text(size = 14, face = "bold"), 
        legend.text = element_text(size = 12, face = "bold"), 
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(face="bold", size = 18), 
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold", color = "black"),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm"))+
  theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"), 
        plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.02, 0.99)) + 
  theme(legend.position = 'none',
        legend.background = element_rect(fill = "white", colour = "black"), 
        legend.text = element_text(face = "bold"))








