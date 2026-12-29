## reformatted clean nearest neighbor / semivariogram analysis 


# Setup -------------------------------------------------------------------

library(geoR)
library(sf)
library(tidyverse)
library(dplyr)
library(sp)
library(patchwork)
library(ade4)

# Run diversity_calculations script first to get working microbe diversity objects:
source("diversity_calculations.R")

# theme for plots
theme <- theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
             axis.title.y = element_text(face="bold", size = 18, margin = margin(r = 10)), 
             axis.text.x = element_text(size = 16),
             axis.text.y = element_text(size = 16),
             axis.title.x = element_text(size = 18, face = "bold",color = "black"),
             plot.margin = unit(c(0.1,0.1,0,0.1),"cm") ,
             strip.text = element_text(face = "bold", size = 16))

# Read in and format latrine locations 
soil_points <- readRDS("soil_points.rds") %>%
  mutate(latrine = Name)
soil_points$latrine <- gsub("^([A-Za-z0-9]+)\\.$", "\\1", soil_points$latrine)
soil_points$latrine <- gsub("^L23\\s+", "L", soil_points$latrine)

soil_points_utm <- soil_points %>%
  st_transform(crs = 32719) #project to UTM to work in meters 





# Data organization and pre-calculations ----------------------------------

# Identify nearest neighbor latrines 
near_mat <- st_distance(soil_points_utm)
diag(near_mat) <- Inf # ignore diagonal self distances 
nearest <- apply(near_mat, 1, which.min) # find point with min dist 

nearest_latrines <- 
  soil_points_utm %>%
  st_drop_geometry() %>%
  mutate(nearest_latrine = latrine[nearest],
         nearest_distance_m = as.numeric(near_mat[cbind(seq_len(nrow(.)), nearest)])) %>%
  dplyr::select(latrine, nearest_latrine, nearest_distance_m)


# Create 16s & 18s location metadata dfs with sample info - separate for seasons because of different sample IDs

# Wet season
loc_metaW_16s <- metadata_wet2_16s %>%
  dplyr::select(-X) %>% #remove X index column
  left_join(soil_points_utm %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine") %>%
  left_join(nearest_latrines %>% dplyr::select(latrine, nearest_latrine, nearest_distance_m), by = "latrine")

loc_metaW_18s <- metadata_wet2_18s %>%
  dplyr::select(-X) %>% 
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine") %>%
  left_join(nearest_latrines %>% dplyr::select(latrine, nearest_latrine, nearest_distance_m), by = "latrine")

# RGM Dry 
loc_metaRGMD_16s <- metaDryRGM2_16s %>%
  dplyr::select(-X) %>% 
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine") %>%
  left_join(nearest_latrines %>% dplyr::select(latrine, nearest_latrine, nearest_distance_m), by = "latrine")

loc_metaRGMD_18s <- metaDryRGM2_18s %>%
  dplyr::select(-X) %>% 
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine") %>%
  left_join(nearest_latrines %>% dplyr::select(latrine, nearest_latrine, nearest_distance_m), by = "latrine")

# put into a list: 

loc_meta_list <- list(
  W16s = loc_metaW_16s,
  W18s = loc_metaW_18s,
  D16s = loc_metaRGMD_16s,
  D18s = loc_metaRGMD_18s
)

# to make separate dfs with coordinate loc for latrines and controls: 

coords_list <- loc_meta_list %>%
  map(~ .x %>%
        group_by(treatment) %>%
        group_split(.keep = TRUE) %>%
        set_names(c("cont", "lats")))

# List of phyloseq objects for 16s/18s and season: 

physeq_list <- list(
  W16s = filt_rare_wet2_16s,
  W18s = filt_rare_wet2_18s,
  D16s = filt_rare_RGMD_16s,
  D18s = filt_rare_RGMD_18s
)

# Subset by treatment 

physeq_subsets <- physeq_list %>%
  map(~ list(
    lats = subset_samples(.x, treatment == "latrine"),
    cont = subset_samples(.x, treatment == "control")
  ))

# Calculate weighted UniFrac distances

wuf_list <- physeq_subsets %>%
  map(~ .x %>%
        map(~ phyloseq::distance(.x, method = "wunifrac")))

# Convert to matrices 

wuf_mat_list <- wuf_list %>%
  map(~ .x %>%
        map(as.matrix))


# Function to calculate geographic distances
get_geo_dist <- function(coords) {
  
  geo <- spDists(
    coords %>% dplyr::select(X, Y) %>% as.matrix(),
    longlat = FALSE
  )
  
  rownames(geo) <- coords$SampleID
  colnames(geo) <- coords$SampleID
  
  geo
}

# Calculate geographic distance matrices
geo_mat_list <- coords_list %>%
  map(~ .x %>%
        map(get_geo_dist))


# This results in a list of matrices and metadata for each data subset (organism x season x treatment combo)
# and sample numbers are row/column names, values are wuf distances 
# ex to see an individual matrix/ metadata df: 
wuf_mat_list$W16s$lats
coords_list$W16s$lats
geo_mat_list$W16s$lats


# Function to combine geographic and UniFrac distances
get_vario_data <- function(geo, uni) {
  
  # Check that both matrices contain the same samples
  if (!setequal(rownames(geo), rownames(uni))) {
    stop("Geographic and UniFrac matrices have different sample IDs")
  }
  
  # Reorder UniFrac matrix to match geographic matrix
  uni <- uni[rownames(geo), rownames(geo), drop = FALSE]
  
  # Extract lower triangle of matrices
  idx <- lower.tri(geo)
  
  tibble(
    sample1 = rownames(geo)[row(geo)[idx]],
    sample2 = colnames(geo)[col(geo)[idx]],
    geographic_distance = geo[idx],
    unifrac = uni[idx]
  )
}

# apply to all data subsets 

vario_data_list <- geo_mat_list %>%
  imap(function(geo_by_trt, dataset) {
    geo_by_trt %>%
      imap(function(geo, trt) {
        get_vario_data(
          geo = geo,
          uni = wuf_mat_list[[dataset]][[trt]]
        )
      })
  })





# Semivariograms ----------------------------------------------------------

# Spherical model: 
spherical_model <- function(h, nugget, sill, range) {
  
  ifelse(
    h <= range,
    nugget + sill * (
      1.5 * (h / range) - 0.5 * (h / range)^3
    ),
    nugget + sill
  )
}


# Look at all graphs to emperically set initial range value 

vario_plots <- vario_data_list %>%
  imap(function(data_by_trt, dataset) {
    
    data_by_trt %>%
      imap(function(data, trt) {
        
        ggplot(data, aes(x = geographic_distance, y = unifrac)) +
          geom_point(alpha = 0.5) + 
          theme_classic() +
          labs(
            title = paste(dataset, trt),
            x = "Geographic distance (m)",
            y = "Weighted UniFrac distance"
          )
      })
  })

wrap_plots(
  vario_plots$W16s$lats,
  vario_plots$W16s$cont,
  vario_plots$W18s$lats,
  vario_plots$W18s$cont,
  vario_plots$D16s$lats,
  vario_plots$D16s$cont,
  vario_plots$D18s$lats,
  vario_plots$D18s$cont,
  ncol = 2
)

# input starting range values: 

start_ranges <- list(
  W16s = c(lats = 100, cont = 1600),
  W18s = c(lats = 250, cont = 750),
  D16s = c(lats = 250, cont = 1000),
  D18s = c(lats = 200, cont = 250)
)


# function to calculate starting nugget and sill values 
# here, nugget is the mean of the 5th percentile wufs and sill is actually the partial sill 

get_start_values <- function(data) {
  
  n_closest <- ceiling(0.05 * nrow(data))
  
  nugget0 <- data %>%
    arrange(geographic_distance) %>%
    slice_head(n = n_closest) %>%
    summarise(value = mean(unifrac)) %>%
    pull(value)
  
  sill0 <- max(data$unifrac) - nugget0
  
  c(
    nugget = nugget0,
    sill = sill0
  )
}

# function to fit the spherical model using start values 

fit_spherical <- function(data, nugget0, sill0, start_range) {
  
  optim(
    par = c(
      nugget = nugget0,
      sill = sill0,
      range = start_range
    ),
    fn = function(par) {
      
      predicted <- spherical_model(
        data$geographic_distance,
        nugget = par[1],
        sill = par[2],
        range = par[3]
      )
      
      sum((data$unifrac - predicted)^2)
    },
    method = "Nelder-Mead"
  )
}

# use both functions to fit variograms for all the data subsets 

vario_fits <- vario_data_list %>%
  imap(function(data_by_trt, dataset) {
    
    data_by_trt %>%
      imap(function(data, trt) {
        
        start_values <- get_start_values(data)
        
        fit_spherical(
          data = data,
          nugget0 = start_values["nugget"],
          sill0 = start_values["sill"],
          start_range = start_ranges[[dataset]][[trt]]
        )
      })
  })

vario_parameters <- vario_fits %>%
  imap_dfr(function(fits_by_trt, dataset) {
    
    fits_by_trt %>%
      imap_dfr(function(fit, trt) {
        
        tibble(
          dataset = dataset,
          treatment = trt,
          nugget = fit$par["nugget.nugget"],
          sill = fit$par["sill.sill"],
          total_sill = fit$par["nugget.nugget"] + fit$par["sill.sill"],
          range = fit$par["range"],
          convergence = fit$convergence
        )
      })
  })

vario_parameters

# function to calculate shared y-axis limits for plots
get_y_limits <- function(data_by_dataset, fits_by_dataset) {
  
  all_values <- imap(data_by_dataset, function(data_by_trt, dataset) {
    
    imap(data_by_trt, function(data, trt) {
      
      fit <- fits_by_dataset[[dataset]][[trt]]
      
      curve_dist <- seq(
        min(data$geographic_distance),
        max(data$geographic_distance),
        length.out = 200
      )
      
      curve_unifrac <- spherical_model(
        curve_dist,
        nugget = fit$par["nugget.nugget"],
        sill = fit$par["sill.sill"],
        range = fit$par["range"]
      )
      
      c(data$unifrac, curve_unifrac)
    })
  }) %>%
    unlist()
  
  y_min <- min(all_values, na.rm = TRUE)
  y_max <- max(all_values, na.rm = TRUE)
  
  y_limits <- c(
    y_min - 0.05 * (y_max - y_min),
    y_max + 0.05 * (y_max - y_min)
  )
  
  y_limits
}

# calculate limits: 
y_limits_16s <- get_y_limits(
  vario_data_list[c("W16s", "D16s")],
  vario_fits[c("W16s", "D16s")]
)

y_limits_18s <- get_y_limits(
  vario_data_list[c("W18s", "D18s")],
  vario_fits[c("W18s", "D18s")]
)

# function to plot all the data subsets

plot_spherical <- function(data, fit, dataset, trt, y_limits) {
  
  nugget <- fit$par["nugget.nugget"]
  sill <- fit$par["sill.sill"]
  range <- fit$par["range"]
  
  curve_data <- data.frame(
    geographic_distance = seq(
      min(data$geographic_distance),
      max(data$geographic_distance),
      length.out = 200
    )
  )
  
  curve_data$unifrac <- spherical_model(
    curve_data$geographic_distance,
    nugget = nugget,
    sill = sill,
    range = range
  )
  
  ggplot(data, aes(x = geographic_distance, y = unifrac)) +
    geom_point(alpha = 0.8, size = 2, color = "#5C53A5") +
    geom_line(
      data = curve_data,
      aes(x = geographic_distance, y = unifrac),
      color = "#FAC484",
      linewidth = 3
    ) +
    geom_hline(yintercept = nugget, linetype = "dashed",
               color = "#EB7F86", linewidth = 1.25) +
    geom_hline(yintercept = nugget + sill, linetype = "dashed",
               color = "#CE6693", linewidth = 1.25) +
    geom_vline(xintercept = range, linetype = "dashed",
               color = "#A059A0", linewidth = 1.25) +
    annotate(
      "text",
      x = range,
      y = max(data$unifrac),
      label = paste0("Range = ", round(range, 1), " m"),
      color = "#A059A0",
      angle = 90,
      vjust = -1,
      hjust = 1,
      size = 5,
      fontface = "bold"
    ) +
    annotate(
      "text",
      x = max(data$geographic_distance) * 0.7,
      y = nugget,
      label = paste0("Nugget = ", round(nugget, 3)),
      color = "#EB7F86",
      vjust = -1,
      size = 5,
      fontface = "bold"
    ) +
    annotate(
      "text",
      x = max(data$geographic_distance) * 0.7,
      y = nugget + sill,
      label = paste0("Sill = ", round(nugget + sill, 3)),
      color = "#CE6693",
      vjust = -1,
      size = 5,
      fontface = "bold"
    ) +
    labs(
      x = "Distance between samples (m)",
      y = "Weighted UniFrac dissimilarity",
      title = paste(dataset, trt)
    ) +
    coord_cartesian(ylim = y_limits) +
    theme_bw() +
    theme
}




plot_spherical <- function(data, fit, dataset, trt, y_limits, plot_title) {
  
  nugget <- fit$par["nugget.nugget"]
  sill <- fit$par["sill.sill"]
  range <- fit$par["range"]
  
  # Set colors based on treatment
  colors <- if (trt == "lats") {
    c(
      points = "#9C6EB0",
      curve = "#F7A7A0",
      nugget = "#EB7F86",
      sill = "#CE6693",
      range = "#A059A0"
    )
  } else {
    c(
      points = "#4DD7CE",
      curve = "#9ACD32",
      nugget = "#4ACD66",
      sill = "#287C8E",
      range = "#56B4E9"
    )
  }
  
  curve_data <- data.frame(
    geographic_distance = seq(
      min(data$geographic_distance),
      max(data$geographic_distance),
      length.out = 200
    )
  )
  
  curve_data$unifrac <- spherical_model(
    curve_data$geographic_distance,
    nugget = nugget,
    sill = sill,
    range = range
  )
  
  ggplot(data, aes(x = geographic_distance, y = unifrac)) +
    geom_point(alpha = 0.8, size = 2, color = colors["points"]) +
    geom_line(
      data = curve_data,
      aes(x = geographic_distance, y = unifrac),
      color = colors["curve"],
      linewidth = 3
    ) +
    geom_hline(yintercept = nugget, linetype = "dashed",
               color = colors["nugget"], linewidth = 1.25) +
    geom_hline(yintercept = nugget + sill, linetype = "dashed",
               color = colors["sill"], linewidth = 1.25) +
    geom_vline(xintercept = range, linetype = "dashed",
               color = colors["range"], linewidth = 1.25) +
    annotate(
      "text",
      x = range,
      y = max(data$unifrac),
      label = paste0("Range = ", round(range, 1), " m"),
      color = colors["range"],
      angle = 90,
      vjust = -1,
      hjust = 1,
      size = 5,
      fontface = "bold"
    ) +
    annotate(
      "text",
      x = max(data$geographic_distance) * 0.7,
      y = nugget,
      label = paste0("Nugget = ", round(nugget, 3)),
      color = colors["nugget"],
      vjust = -1,
      size = 5,
      fontface = "bold"
    ) +
    annotate(
      "text",
      x = max(data$geographic_distance) * 0.7,
      y = nugget + sill,
      label = paste0("Sill = ", round(nugget + sill, 3)),
      color = colors["sill"],
      vjust = -1,
      size = 5,
      fontface = "bold"
    ) +
    labs(
      x = "Distance between samples (m)",
      y = "Weighted UniFrac dissimilarity",
      title = plot_title
    ) +
    coord_cartesian(ylim = y_limits) +
    theme_bw() +
    theme
}





vario_plots_fitted <- vario_data_list %>%
  imap(function(data_by_trt, dataset) {
    
    y_lim <- if (dataset %in% c("W16s", "D16s")) {
      y_limits_16s
    } else {
      y_limits_18s
    }
    
    data_by_trt %>%
      imap(function(data, trt) {
        
        plot_title <- paste(
          switch(dataset,
                 W16s = "Wet season prokaryotes",
                 W18s = "Wet season eukaryotes",
                 D16s = "Dry season prokaryotes",
                 D18s = "Dry season eukaryotes"),
          switch(trt,
                 lats = "(latrines)",
                 cont = "(references)")
        )
        
        plot_spherical(
          data = data,
          fit = vario_fits[[dataset]][[trt]],
          dataset = dataset,
          trt = trt,
          y_limits = y_lim,
          plot_title = plot_title
        )
      })
  })


# view the plots 
vario_plots_fitted$W16s$lats
vario_plots_fitted$W16s$cont
vario_plots_fitted$W18s$lats
vario_plots_fitted$W18s$cont
vario_plots_fitted$D16s$lats
vario_plots_fitted$D16s$cont
vario_plots_fitted$D18s$lats
vario_plots_fitted$D18s$cont

# 16s 

wrap_plots(
  vario_plots_fitted$W16s$lats,
  vario_plots_fitted$W16s$cont,
  vario_plots_fitted$D16s$lats,
  vario_plots_fitted$D16s$cont,
  ncol = 2
)

# 18s 

wrap_plots(
  vario_plots_fitted$W18s$lats,
  vario_plots_fitted$W18s$cont,
  vario_plots_fitted$D18s$lats,
  vario_plots_fitted$D18s$cont,
  ncol = 2
)

# export 1400 x 1200



# semivariogram plot variations -------------------------------------------

#move model parameters to upper corner 

plot_spherical <- function(data, fit, dataset, trt, y_limits, plot_title) {
  
  nugget <- fit$par["nugget.nugget"]
  sill <- fit$par["sill.sill"]
  range <- fit$par["range"]
  
  # Set colors based on treatment
  # Set colors based on treatment
  colors <- if (trt == "lats") {
    c(
      points = "#BBA0FC",  # Purple
      curve = "#9C6EB0",   # Pink
      nugget = "#ffa62b",  # Orange
      sill = "#cfb53b",    # Blue
      range = "#007783"    # Green
    )
  } else {
    c(
      points = "#93CAe0",  # Cyan
      curve = "#4DD7CE",   # Sage teal
      nugget = "#ffa62b",  # Orange
      sill = "#cfb53b",    # Blue
      range = "#007783"    # Green
    )
  }
  
  # Generate fitted spherical variogram curve
  curve_data <- data.frame(
    geographic_distance = seq(
      min(data$geographic_distance),
      max(data$geographic_distance),
      length.out = 200
    )
  )
  
  curve_data$unifrac <- spherical_model(
    curve_data$geographic_distance,
    nugget = nugget,
    sill = sill,
    range = range
  )
  
  # Plot
  ggplot(data, aes(x = geographic_distance, y = unifrac)) +
    
    geom_point(
      alpha = 0.8,
      size = 2,
      color = colors["points"]
    ) +
    
    geom_line(
      data = curve_data,
      aes(x = geographic_distance, y = unifrac),
      color = colors["curve"],
      linewidth = 3
    ) +
    
    # Nugget reference line
    geom_hline(
      yintercept = nugget,
      linetype = "dashed",
      color = colors["nugget"],
      linewidth = 1.25
    ) +
    
    # Sill reference line
    geom_hline(
      yintercept = nugget + sill,
      linetype = "dashed",
      color = colors["sill"],
      linewidth = 1.25
    ) +
    
    # Range reference line
    geom_vline(
      xintercept = range,
      linetype = "dashed",
      color = colors["range"],
      linewidth = 1.25
    ) +
    
    # Nugget annotation
    annotate(
      "label",
      x = Inf, y = Inf,
      label = paste0("Nugget = ", round(nugget, 3)),
      hjust = 1.1,
      vjust = 1.1,
      size = 5,
      fontface = "bold",
      color = colors["nugget"],
      fill = "white",
      label.size = 0
    ) +
    
    # Sill annotation
    annotate(
      "label",
      x = Inf, y = Inf,
      label = paste0("Sill = ", round(nugget + sill, 3)),
      hjust = 1.1,
      vjust = 2.5,
      size = 5,
      fontface = "bold",
      color = colors["sill"],
      fill = "white",
      label.size = 0
    ) +
    
    # Range annotation
    annotate(
      "label",
      x = Inf, y = Inf,
      label = paste0("Range = ", round(range, 1), " m"),
      hjust = 1.1,
      vjust = 3.9,
      size = 5,
      fontface = "bold",
      color = colors["range"],
      fill = "white",
      label.size = 0
    ) +
    
    labs(
      x = "Distance between samples (m)",
      y = "Weighted UniFrac dissimilarity",
      title = plot_title
    ) +
    
    coord_cartesian(ylim = y_limits) +
    
    theme_bw() +
    theme
}



# make a map: 

# create df with site locations 
range_points <- imap_dfr(coords_list, function(by_trt, dataset) {
  
  imap_dfr(by_trt, function(coords, trt) {
    
    fitted_range <- vario_parameters %>%
      filter(dataset == !!dataset,
             treatment == !!trt) %>%
      pull(range)
    
    coords %>%
      distinct(latrine, X, Y) %>%
      mutate(
        dataset = dataset,
        treatment = trt,
        range_m = fitted_range[1]
      )
  })
})

# Convert coordinates to sf
range_points_sf <- st_as_sf(
  range_points,
  coords = c("X", "Y"),
  crs = st_crs(soil_points_utm)
)

# create buffers with range values 
range_buffers <- range_points_sf %>%
  group_by(dataset, treatment, range_m) %>%
  group_split() %>%
  map(~ st_buffer(.x, dist = unique(.x$range_m))) %>%
  bind_rows()

# map 
treatment_colors <- c(
  cont = "#4DD7CE",
  lats = "#9C6EB0"
)

ggplot() +
  geom_sf(
    data = range_buffers,
    aes(fill = treatment),
    color = NA,
    alpha = 0.15
  ) +
  geom_sf(
    data = range_buffers,
    aes(color = treatment),
    fill = NA,
    linewidth = 0.4
  ) +
  geom_sf(
    data = range_points_sf,
    aes(color = treatment),
    size = 1.5,
    alpha = 0.9
  ) +
  scale_fill_manual(values = treatment_colors) +
  scale_color_manual(values = treatment_colors) +
  facet_grid(dataset ~ treatment) +
  labs(
    x = "Easting (m)",
    y = "Northing (m)",
    fill = "Treatment",
    color = "Treatment"
  ) +
  coord_sf() +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95"),
    panel.grid = element_line(color = "grey90")
  )


# Mantel tests ------------------------------------------------------------

# To see if WUFs significantly correlated with geo distance
# using Spearman correlation to account for non-linear relationships 

# run mantel tests on all data subsets: 
mantel_results <- imap(wuf_mat_list, function(mats_by_trt, dataset) {
  
  imap(mats_by_trt, function(uni, trt) {
    
    geo <- geo_mat_list[[dataset]][[trt]]
    
    # Match sample ordering
    uni <- uni[rownames(geo), rownames(geo)]
    
    # Mantel test
    vegan::mantel(
      as.dist(uni),
      as.dist(geo),
      method = "spearman",
      permutations = 9999
    )
  })
})


# results: 
mantel_summary <- imap_dfr(mantel_results, function(results_by_trt, dataset) {
  
  imap_dfr(results_by_trt, function(result, trt) {
    
    tibble(
      dataset = dataset,
      treatment = trt,
      mantel_r = unname(result$statistic),
      p_value = result$signif
    )
  })
})

mantel_summary






















































































































