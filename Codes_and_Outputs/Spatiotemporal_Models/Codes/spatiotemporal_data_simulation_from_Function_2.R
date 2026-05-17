############################################################################################
########################		output     ##################################################
############################################################################################

## The code generates two outputs:

## 1. "simulated_spatiotemporal_data_using_Function_2.Rdata": This file contains a list named "simulated_data", which has two components:
##   - The first component is a 90000x2 location matrix with its rows representing the coordinates of pixel centers.
##   - The second component is a 90000x25 matrix containing the simulated spatial data.

## 2. "simulated_spatiotemporal_data_using_Function_2.pdf":  
##   This file includes a spatial plot visualizing the above simulated data. 

## File Location:
##   - "Spatiotemporal_Models/Simulation_Studies/Function_2/"

######################################################################################################
##################    spatiotemporal data simulation using Function-3    #####################
######################################################################################################

set.seed(7777)

library(ggplot2)

S_unique = 301

grid_numbers = S_unique - 1

longitude = seq(0, 1, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

latitude = seq(0, 1, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

location = unname(as.matrix(expand.grid(longitude, latitude)))

S = nrow(location)

T <- 25

constant_matrix <- cbind(15*sqrt(( (T + (1:T))/T))/(log(1 + (T +(1:T))/T)), 
						5*abs(cos(2*pi*((T+1 -(1:T))/T))), 
						5*log(1 + (T+1 -(1:T))/T)) + 
						matrix(rnorm(3*T, 0 , 1), T, 3)
				
spatiotemporal_data <- matrix(-9999, S, T)

for(t in 1:T)
	{

	spatiotemporal_data[,t] = constant_matrix[t, 1]*log(1 + location[ , 1])/ (1 + location[ , 2]^2) + constant_matrix[t, 2]* sin(2*pi*location[ , 1]) * cos(2*pi*location[ , 2]) + constant_matrix[t, 3] * location[ , 1]^2 * (1 - location[ , 2]^2)

	}

##############################################################################################################################

## save the data

simulated_data = list(location = location, data = spatiotemporal_data)

save(simulated_data, file = paste0("Spatiotemporal_Models/Simulation_Studies/Function_2/simulated_spatiotemporal_data_using_Function_2.Rdata"))

##############################################################################################################################

## Map the data 

pdf(paste0("Spatiotemporal_Models/Simulation_Studies/Function_2/simulated_spatiotemporal_data_using_Function_2.pdf"), height = 7, width = 19)

data_location <- data.frame(cbind(location, data))

names(data_location) <- c("longitude", "lattitude", "Data")

g.col<- (colorRampPalette(c("blue", "cyan", "orange", "yellow", "darkolivegreen1", "forestgreen","red", "red4")))(1000)

plot_data = data.frame(x = rep(location[,1], T), y = rep(location[ , 2], T), data1 = c(spatiotemporal_data), times = factor(rep(paste0("t = ", 1:T), each = S), levels = paste0("t = ", 1:T)))

range_color_bar = range(spatiotemporal_data)
breaks_color_bar <- seq(range_color_bar[1], range_color_bar[2], length.out = 7)

pp <- ggplot(data = plot_data, aes(x = x, y = y, fill = data1)) +
  geom_raster()+
  facet_wrap(~times, ncol = 9)+
  scale_fill_gradientn(colours = g.col, 
                       limits = c(range_color_bar[1] - 0.01, range_color_bar[2] + 0.01), 
                       breaks = round(breaks_color_bar, 2)) +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), strip.text = element_text(size=15)) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank())+
  theme(legend.position = c(0.9, 0.15), legend.direction='horizontal', legend.title = element_blank(), legend.key.width  = unit(1.5, 'cm'), legend.text = element_text(angle = 90, vjust = 0.5))

print(pp)

dev.off()

##############################################################################################################################
