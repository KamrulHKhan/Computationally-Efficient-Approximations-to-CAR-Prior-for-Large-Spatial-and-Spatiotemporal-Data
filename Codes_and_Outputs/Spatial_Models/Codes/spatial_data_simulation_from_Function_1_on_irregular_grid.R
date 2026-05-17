############################################################################################
########################		output     ##################################################
############################################################################################

## The code generates two outputs:

## 1. "simulated_spatial_data_using_Function_1_from_irregular_grid.Rdata": This file includes an 'sf' object (and/or 'data.frame') named "simulated_data". The primary components are:
##    - geometry: a list of length 83,280 representing the geometries of U.S. census tracts.
##    - data: a numeric vector of length 83,280 representing the simulated data.

## 2. "simulated_spatial_data_plot_using_Function_1_from_irregular_grid.pdf":  
##   This file includes a spatial plot visualizing the above simulated data. 

## File Location:
##   - "Spatial_Models/Simulation_Studies/Function_1/"

######################################################################################################
##################    spatial data simulation using Function-1 on irregular grid #####################
######################################################################################################

set.seed(123456)

library(tigris)
library(sf)
library(dplyr)
library(igraph)
library(spdep)
library(ggplot2)
options(tigris_use_cache = TRUE)

states <- c(state.abb, "DC")   # all 50 + DC

us_tracts_cb <- lapply(states, function(st) {
  tracts(state = st, cb = TRUE, class = "sf")
}) %>%
  bind_rows()

W_list <- us_tracts_cb %>%
					poly2nb()

S = length(W_list)

group_connected_components <- graph_from_adj_list(W_list, mode = "all") %>%
								components() %>%
								groups()

## simulate the data from the following function
## 10 + 15 * ln(1 + x)/(1 + y^2) + 11 * sin(2 \pi x) * cos(2 \pi y) + 5 * x^2 * (1 - y^2)

simulated_data <- us_tracts_cb %>%
  slice(group_connected_components[[1]]) %>%
  mutate(
    centroid = st_centroid(geometry),
    X = st_coordinates(centroid)[, 1],
    Y = st_coordinates(centroid)[, 2],
    X_scaled = (X - min(X)) / (max(X) - min(X)),
    Y_scaled = (Y - min(Y)) / (max(Y) - min(Y)),
	data = 10 + 15*log(1 + X_scaled)/ (1 + Y_scaled^2) + 11* sin(2*pi*X_scaled) * cos(2*pi*Y_scaled) + 5 * X_scaled^2 * (1 - Y_scaled^2)
  )

##############################################################################################################################

## save the data

save(simulated_data, file = paste0("Spatial_Models/Simulation_Studies/Function_1/simulated_spatial_data_using_Function_1_from_irregular_grid.Rdata"))

##############################################################################################################################

## Map the data 

pdf(paste0("Spatial_Models/Simulation_Studies/Function_1/simulated_spatial_data_plot_using_Function_1_from_irregular_grid.pdf"), , height = 5, width = 8)

g.col<- (colorRampPalette(c("blue", "cyan", "orange", "yellow", "darkolivegreen1", "forestgreen","red", "red4")))(1000)

color_bar_range <- range(simulated_data$data)

pp <- ggplot(simulated_data, aes(fill = data)) + 
  geom_sf(color = NA) + 
  scale_fill_gradientn(colours = g.col, 
					   limits = c(color_bar_range[1], color_bar_range[2]), 
					   breaks = round(seq(color_bar_range[1]+0.01, color_bar_range[2]-0.01, length.out = 5), 2))+
  theme(axis.title.x = element_blank(), 
		axis.text.x = element_blank(), 
		axis.ticks.x = element_blank(), 
		axis.title.y = element_blank(), 
		axis.text.y = element_blank(), 
		axis.ticks.y = element_blank(),
		panel.grid.major = element_blank(), 
		panel.grid.minor = element_blank(), 
		panel.background = element_blank(), 
		legend.title = element_blank()
		)

print(pp)

dev.off()