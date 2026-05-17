############################################################################################
########################		Input     ##################################################
############################################################################################

#The script prompts the user to select one of five options by entering a number (1 to 6) corresponding to different datasets:

## 1: Nonstationary spatial data  
## 2: Spatial Function-1 on irregular grid
## 3: Spatial Function-1 on large, regular grid
## 4: US median home value data  
## 5: Spatiotemporal Function-2  
## 6: Brightness data  

## Based on the user's selection ("data_name"), the appropriate dataset is loaded, and a list of region id numbers for neighbors ("W_list") is constructed using the coordinates from the data.

############################################################################################
########################		Output     ##################################################
############################################################################################

## The script saves a list of region id numbers for neighbors ("W_list") for the selected dataset.

## "W_list_{dataname}.Rdata": This file contains a list named "W_list", which holds the region ID numbers corresponding to the neighbors of each observation. Here"{dataname}" should be replaced with the appropriate dataset name based on the input number:
##   - "nonstationary_data" for input "1"
##   - "Function_1_from_irregular_grid" for input "2"
##   - "Function_1_from_regular_grid" for input "3"
##   - "US_median_home_value_data" for input "4"
##   - "Function_2" for input "5"
##   - "Brightness_data" for input "6"

## Output File Locations:
##   - For input "1": "Spatial_Models/Simulation_Studies/Nonstationary_data/"
##   - For input "2": "Spatial_Models/Simulation_Studies/Function_1/"
##   - For input "3": "Spatial_Models/Simulation_Studies/Function_1/"
##   - For input "4": "Spatial_Models/Real_Data_Analysis/"
##   - For input "5": "Spatiotemporal_Models/Simulation_Studies/Function_2/"
##   - For input "6": "Spatiotemporal_Models/Real_Data_Analysis/"

################################################################################################################
###############    Eigenpairs and g-inverse approximation of Laplacian matrix Calculation     ##################
################################################################################################################

set.seed(7777)

## Loading necessary packages
#library(fields)	## for rdist in neighborhood matrix construction 
library(Matrix)
library(RSpectra)
library(DAAG)
library(spdep)

cat("Press 1 for nonstationary spatial data\n")
cat("Press 2 for spatial data from Function-1 on irregular grid\n")
cat("Press 3 for spatial data from Function-1 on large, regular grid\n")
cat("Press 4 for US median home value data\n")
cat("Press 5 for spatiotemporal data from Function-2\n")
cat("Press 6 for spatiotemporal Brightness data\n")

data_name <- as.numeric(readline(prompt = "Enter your choice: "))

constant = 1.05

if(data_name == 1) {
	load(paste0("Spatial_Models/Simulation_Studies/Nonstationary_data/simulated_spatial_data_list_using_nonstationary_model.Rdata"))

	location = simulated_data$location
	
	x_loc = sort(unique(location[,1]))

	x_dist= x_loc[2] - x_loc[1]

	y_loc = sort(unique(location[,2]))

	y_dist= y_loc[2] - y_loc[1]

	W_list = dnearneigh(location, d1 = 0, d2 = constant*sqrt(x_dist^2 + y_dist^2))

	save(W_list, file = paste0("Spatial_Models/Simulation_Studies/Nonstationary_data/W_list_nonstationary_data.Rdata"))
	}


if(data_name == 2) {
	load(paste0("Spatial_Models/Simulation_Studies/Function_1/simulated_spatial_data_using_Function_1_from_irregular_grid.Rdata"))

	W_list <- simulated_data %>%
		poly2nb()

	save(W_list, file = paste0("Spatial_Models/Simulation_Studies/Function_1/W_list_Function_1_from_irregular_grid.Rdata"))

	}

if(data_name == 3) {
	load(paste0("Spatial_Models/Simulation_Studies/Function_1/simulated_spatial_data_using_Function_1_from_regular_grid.Rdata"))
	
	location = simulated_data$location
	
	x_loc = sort(unique(location[,1]))

	x_dist= x_loc[2] - x_loc[1]

	y_loc = sort(unique(location[,2]))

	y_dist= y_loc[2] - y_loc[1]

	W_list = dnearneigh(location, d1 = 0, d2 = constant*sqrt(x_dist^2 + y_dist^2))

	save(W_list, file = paste0("Spatial_Models/Simulation_Studies/Function_1/W_list_Function_1_from_regular_grid.Rdata"))
	}

if(data_name == 4) {
	load(paste0("Spatial_Models/Real_Data_Analysis/US_median_home_value_data_cleaned.Rdata"))	
	
	W_list <- data_cleaned %>%
		poly2nb()

	save(W_list, file = paste0("Spatial_Models/Real_Data_Analysis/W_list_US_median_home_value_data.Rdata"))

	}

if(data_name == 5) {
	load(paste0("Spatiotemporal_Models/Simulation_Studies/Function_2/simulated_spatiotemporal_data_using_Function_2.Rdata"))
	
	location = simulated_data$location
	
	x_loc = sort(unique(location[,1]))

	x_dist= x_loc[2] - x_loc[1]

	y_loc = sort(unique(location[,2]))

	y_dist= y_loc[2] - y_loc[1]

	W_list = dnearneigh(location, d1 = 0, d2 = constant*sqrt(x_dist^2 + y_dist^2))

	save(W_list, file = paste0("Spatiotemporal_Models/Simulation_Studies/Function_2/W_list_Function_2.Rdata"))
	}

if(data_name == 6) {

	load(paste0("Spatiotemporal_Models/Real_Data_Analysis/Brightness_data_in_coarse_resolution.Rdata"))
	
	location = coarse_creation$location
		
	x_loc = sort(unique(location[,1]))

	x_dist= x_loc[2] - x_loc[1]

	y_loc = sort(unique(location[,2]))

	y_dist= y_loc[2] - y_loc[1]

	W_list = dnearneigh(location, d1 = 0, d2 = constant*sqrt(x_dist^2 + y_dist^2))

	save(W_list, file = paste0("Spatiotemporal_Models/Real_Data_Analysis/W_list_Brightness_data.Rdata"))
	}

