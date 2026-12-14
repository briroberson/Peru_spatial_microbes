
# Flow connection beta diversity ------------------------------------------

# Setup -------------------------------------------------------------------

library(geoR)
library(sf)
library(tidyverse)
library(sfnetworks)
library(tidygraph)
library(dplyr)
library(sp)
library(patchwork)
library(ade4)
library(tmap)

Sys.setetmapSys.setenv(SHAPE_RESTORE_SHX = "YES")
tmap_mode("view")


# Run diversity_calculations script first to get working microbe diversity objects:
source("diversity_calculations.R")

# Run NN analysis for sample-level dfs: 
source("NN_semivariograms_mantels.R")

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


# read in topographic info 
lat_topo <- read_csv("latrine_topo_means_15m.csv") %>%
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
    latrine = LATRINEID)

# identify groups of latrines connected on same flow paths for analysis 

# for latrines that have soil samples, keep only those conncted to another by flow path
lat_flow <- lat_topo %>%
  filter(latrine %in% soil_points$latrine) %>%
  mutate(flow_id = as.character(flow_id)) %>%
  separate_rows(flow_id, sep = ",") %>%
  mutate(flow_id = str_trim(flow_id)) %>%
  filter(!is.na(flow_id), flow_id != "") %>%
  distinct(latrine, flow_id) %>%
  group_by(flow_id) %>%
  filter(n_distinct(latrine) >= 2) %>%
  ungroup()


# filter point locations for these latrines 
soil_points_flow <- soil_points_utm %>%
  filter(latrine %in% lat_flow$latrine) %>%
  distinct(latrine, .keep_all = TRUE)

# read in flow path shapefile 
hydro_con <- st_read("hydro_connectivity.shp") %>%
  st_zm(drop = TRUE, what = "ZM") %>%
  st_set_crs(32719)

# dissolve geometry to identify shared flow paths 
hydro_dissolved <- hydro_con %>%
  st_geometry() %>%
  st_union() %>%
  st_line_merge() %>%
  st_cast("LINESTRING") %>%
  st_as_sf() %>%
  mutate(line_id = row_number())


# initial network 
flow_network <- hydro_dissolved %>%
  as_sfnetwork(directed = FALSE) %>%
  convert(to_spatial_subdivision)

# identify connected flow paths (ie components)
flow_nodes <- flow_network %>%
  activate("nodes") %>%
  mutate(component = group_components()) %>%
  st_as_sf()

flow_edges <- flow_network %>%
  activate("edges") %>%
  st_as_sf() %>%
  mutate(component = flow_nodes$component[from])


near_edges <- st_is_within_distance(
  soil_points_flow,
  flow_edges,
  dist = 15 # 15m buffer
)

soil_points_flow$components_nearby <- lapply(
  near_edges,
  function(i) unique(flow_edges$component[i])
)

soil_points_flow %>%
  st_drop_geometry() %>%
  dplyr::select(latrine, components_nearby) %>%
  unnest_longer(components_nearby)

soil_points_flow <- soil_points_flow %>%
  mutate(
    target_component = case_when(
      latrine %in% c("L70", "L71", "L73") ~ 3L,
      latrine %in% c("L85", "L91") ~ 7L,
      latrine %in% c("L60", "L94") ~ 4L,
      latrine %in% c("L80", "L81") ~ 51L
    )
  )

snap_lines <- st_sfc(
  lapply(seq_len(nrow(soil_points_flow)), function(i) {
    
    st_nearest_points(
      st_geometry(soil_points_flow[i, ]),
      st_union(st_geometry(
        flow_edges %>%
          filter(component ==
                   soil_points_flow$target_component[i])
      ))
    )[[1]]
    
  }),
  crs = st_crs(soil_points_flow)
)

snapped_plot <- st_sf(
  latrine = soil_points_flow$latrine,
  target_component = soil_points_flow$target_component,
  geometry = st_cast(snap_lines, "POINT")[
    seq(2, 2 * length(snap_lines), by = 2)
  ]
)


tm_shape(flow_edges %>%
           filter(component %in% c(3, 4, 7, 51)) %>%
           mutate(component = factor(component))) +
  tm_lines(col = "component", lwd = 3) +
  
  tm_shape(st_as_sf(snap_lines)) +
  tm_lines(col = "black", lwd = 2) +
  
  tm_shape(soil_points_flow %>% dplyr::select(latrine)) +
  tm_symbols(fill = "red", size = 0.1) +
  
  tm_shape(snapped_plot) +
  tm_symbols(fill = "orange", size = 0.1) +
  tm_text("latrine")

# blended network 

flow_network <- st_network_blend(
  flow_network,
  snapped_plot,
  tolerance = units::set_units(0.001, "m")
)

flow_nodes <- flow_network %>%
  activate("nodes") %>%
  st_as_sf()

latrine_nodes <- st_nearest_feature(
  snapped_plot,
  flow_nodes
)

# calculate distances

flow_network <- flow_network %>%
  activate("edges") %>%
  mutate(length_m = as.numeric(edge_length()))

# create distance matrix 

flow_dist_mat <- st_network_cost(
  flow_network,
  from = latrine_nodes,
  to = latrine_nodes,
  weights = "length_m"
)

rownames(flow_dist_mat) <- snapped_plot$latrine
colnames(flow_dist_mat) <- snapped_plot$latrine
round(flow_dist_mat, 1) # worked 




# spatial autocorrelation data setup ----------------------------------------

# function to get flow distances between samples 
get_flow_dist <- function(coords) {
  
  # Retain samples associated with connected latrines
  coords <- coords %>%
    filter(latrine %in% rownames(flow_dist_mat))
  
  # Extract flow distances using latrine IDs
  flow <- flow_dist_mat[
    coords$latrine,
    coords$latrine,
    drop = FALSE
  ]
  
  # Replace latrine IDs with sample IDs
  rownames(flow) <- coords$SampleID
  colnames(flow) <- coords$SampleID
  
  flow
}

# apply to all data subsets 
flow_mat_list <- coords_list %>%
  map(~ .x %>%
        map(get_flow_dist))

# to see a subset: 
flow_mat_list$D16s$lats

# to combine flow path dists & WUFs, keep only connected samples
flow_data_list <- flow_mat_list %>%
  imap(function(flow_by_trt, dataset) {
    
    flow_by_trt %>%
      imap(function(flow, trt) {
        
        uni <- wuf_mat_list[[dataset]][[trt]]
        
        # Subset UniFrac matrix to matching samples
        uni <- uni[
          rownames(flow),
          rownames(flow),
          drop = FALSE
        ]
        
        get_vario_data(
          geo = flow,
          uni = uni
        ) %>%
          rename(flow_distance = geographic_distance) %>%
          filter(is.finite(flow_distance))
      })
  })




# semivariogram plots -----------------------------------------------------


# these latrines are all very close together, so use standard initial parameter values 
flow_start_ranges <- list(
  W16s = c(lats = 150, cont = 5),
  W18s = c(lats = 200, cont = 200),
  D16s = c(lats = 150, cont = 150),
  D18s = c(lats = 150, cont = 150)
)

# to estmate parameters
get_flow_start_values <- function(data) {
  
  n_closest <- ceiling(0.05 * nrow(data))
  
  nugget0 <- data %>%
    arrange(flow_distance) %>%
    slice_head(n = n_closest) %>%
    summarise(value = mean(unifrac)) %>%
    pull(value)
  
  sill0 <- max(data$unifrac) - nugget0
  
  c(
    nugget = nugget0,
    sill = sill0
  )
}

spherical_model <- function(h, nugget, sill, range) {
  
  ifelse(
    h <= range,
    nugget + sill * (
      1.5 * (h / range) - 0.5 * (h / range)^3
    ),
    nugget + sill
  )
}

fit_flow_spherical <- function(data, range0) {
  
  start <- get_flow_start_values(data)
  
  optim(
    par = c(
      nugget = unname(start["nugget"]),
      sill = unname(start["sill"]),
      range = range0
    ),
    
    fn = function(par) {
      
      predicted <- spherical_model(
        h = data$flow_distance,
        nugget = par["nugget"],
        sill = par["sill"],
        range = par["range"]
      )
      
      sum((data$unifrac - predicted)^2)
    },
    
    method = "L-BFGS-B",
    lower = c(0, 0, 0.001)
  )
}

# apply to all subsets 
flow_fits <- flow_data_list %>%
  imap(function(data_by_trt, dataset) {
    
    data_by_trt %>%
      imap(function(data, trt) {
        
        fit_flow_spherical(
          data = data,
          range0 = flow_start_ranges[[dataset]][[trt]]
        )
      })
  })

flow_fit_summary <- imap_dfr(
  flow_fits, function(fits_by_trt, dataset) {
    
    imap_dfr(fits_by_trt, function(fit, trt) {
      
      tibble(
        dataset = dataset,
        treatment = trt,
        nugget = unname(fit$par["nugget"]),
        partial_sill = unname(fit$par["sill"]),
        sill = nugget + partial_sill,
        range = unname(fit$par["range"]),
        convergence = fit$convergence
      )
    })
  })

flow_fit_summary

# function to calculate shared y-axis limits for flow-path plots
get_flow_y_limits <- function(data_by_dataset, fits_by_dataset) {
  
  all_values <- imap(data_by_dataset, function(data_by_trt, dataset) {
    
    imap(data_by_trt, function(data, trt) {
      
      fit <- fits_by_dataset[[dataset]][[trt]]
      
      curve_dist <- seq(
        min(data$flow_distance),
        max(data$flow_distance),
        length.out = 200
      )
      
      curve_unifrac <- spherical_model(
        curve_dist,
        nugget = fit$par["nugget"],
        sill = fit$par["sill"],
        range = fit$par["range"]
      )
      
      c(
        data$unifrac,
        curve_unifrac,
        fit$par["nugget"],
        fit$par["nugget"] + fit$par["sill"]
      )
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

# calc limits 
flow_y_limits_16s <- get_flow_y_limits(
  flow_data_list[c("W16s", "D16s")],
  flow_fits[c("W16s", "D16s")]
)

flow_y_limits_18s <- get_flow_y_limits(
  flow_data_list[c("W18s", "D18s")],
  flow_fits[c("W18s", "D18s")]
)

# to plot
flow_plots_fitted <- flow_data_list %>%
  imap(function(data_by_trt, dataset) {
    
    y_lim <- if (dataset %in% c("W16s", "D16s")) {
      flow_y_limits_16s
    } else {
      flow_y_limits_18s
    }
    data_by_trt %>%
      imap(function(data, trt) {
        
        # Match parameter names to original plotting function
        fit <- flow_fits[[dataset]][[trt]]
        
        names(fit$par) <- c(
          "nugget.nugget",
          "sill.sill",
          "range"
        )
        
        plot_title <- paste(
          switch(dataset,
                 W16s = "Wet 16S",
                 W18s = "Wet 18S",
                 D16s = "Dry 16S",
                 D18s = "Dry 18S"),
          switch(trt,
                 lats = "Latrines",
                 cont = "References")
        )
        
        plot_spherical(
          data = data %>%
            rename(geographic_distance = flow_distance),
          fit = fit,
          dataset = dataset,
          trt = trt,
          y_limits = y_lim,
          plot_title = plot_title
        ) +
          labs(x = "Flow-path distance (m)")
      })
  })

flow_plots_fitted <- flow_plots_fitted %>%
  map(~ .x %>%
        map(function(p) {
          
          # Range label: move away from vertical line
          p$layers[[6]]$aes_params$vjust <- -0.5
          
          # Nugget label: move below horizontal line
          p$layers[[7]]$aes_params$vjust <- -0.5
          
          # Sill label: move above horizontal line
          p$layers[[8]]$aes_params$vjust <- -3
          
          p
        }))

# Wet season: 
wrap_plots(
  flow_plots_fitted$W16s$lats,
  flow_plots_fitted$W16s$cont,
  flow_plots_fitted$W18s$lats,
  flow_plots_fitted$W18s$cont,
  ncol = 2
)

# spearman's corrrelation coefficients: (no mantel here bc not enough sample size when working with multiple flow groups)
flow_spearman_wet <- imap_dfr(
  flow_data_list[c("W16s", "W18s")],
  function(data_by_trt, dataset) {
    
    imap_dfr(data_by_trt, function(data, trt) {
      
      tibble(
        dataset = dataset,
        treatment = trt,
        rho = cor(
          data$flow_distance,
          data$unifrac,
          method = "spearman",
          use = "complete.obs"
        )
      )
    })
  }
)

flow_spearman_wet


