############################################################################################
########################		output     ##################################################
############################################################################################

## The code generates two outputs:

## 1. "simulated_spatial_data_using_Function_1_from_regular_grid.Rdata": This file contains a list named "simulated_data", which has two components:
##   - The first component is a 202500x2 location matrix with its rows representing the coordinates of pixel centers.
##   - The second component is a 202500x1 matrix containing the simulated spatial data.

## 2. "simulated_spatial_data_plot_using_Function_1_from_regular_grid.pdf":  
##   This file includes a spatial plot visualizing the above simulated data. 

## File Location:
##   - "Spatial_Models/Simulation_Studies/Function_1/"

######################################################################################################
##################    spatial data simulation using Function-1    #####################
######################################################################################################

set.seed(123456)

library(ggplot2)

S_unique = 451 

grid_numbers = S_unique - 1

longitude = seq(0, 1, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

latitude = seq(0, 1, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

location = unname(as.matrix(expand.grid(longitude, latitude)))

S = nrow(location)

## 10 + 15 * ln(1 + x)/(1 + y^2) + 11 * sin(2 \pi x) * cos(2 \pi y) + 5 * x^2 * (1 - y^2)

data = matrix(10 + 15*log(1 + location[ , 1])/ (1 + location[ , 2]^2) + 11* sin(2*pi*location[ , 1]) * cos(2*pi*location[ , 2]) + 5 * location[ , 1]^2 * (1 - location[ , 2]^2), nrow = S)

##############################################################################################################################

## save the data

simulated_data = list(location = location, data = data)

save(simulated_data, file = paste0("Spatial_Models/Simulation_Studies/Function_1/simulated_spatial_data_using_Function_1_from_regular_grid.Rdata"))

##############################################################################################################################

## Map the data 

pdf(paste0("Spatial_Models/Simulation_Studies/Function_1/simulated_spatial_data_plot_using_Function_1_from_regular_grid.pdf"), height = 6, width = 6.6)

data_location <- data.frame(cbind(location, data))

names(data_location) <- c("longitude", "lattitude", "Data")

g.col<- (colorRampPalette(c("blue", "cyan", "orange", "yellow", "darkolivegreen1", "forestgreen","red", "red4")))(1000)

color_bar_range <- range(data_location$Data)

pp <- ggplot(data_location, aes(longitude, lattitude)) +
		geom_raster(aes(fill = Data))+
		scale_fill_gradientn(colours = g.col, limits = c(color_bar_range[1], color_bar_range[2]), breaks = round(seq(color_bar_range[1]+0.01, color_bar_range[2]-0.01, length.out = 5), 2))+
		theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
		theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), legend.title = element_blank())+
		guides(fill = guide_colourbar(barheight = 26.5))

print(pp)

dev.off()

##############################################################################################################################
