######################################################################################################
######################################      data creation         ####################################
######################################################################################################

cat("Press 1 to simulate spatial data for parameter estimation\n")
cat("Press 2 to simulate form nonstationary spatial data\n")
cat("Press 3 to simulate spatial data from Function-1 on irregular grid\n")
cat("Press 4 to simulate spatial data from Function-1 on large, regular grid\n")
cat("Press 5 to generate US median home value data\n")
cat("Press 6 to simulate spatiotemporal data for parameter estimation\n")
cat("Press 7 to simulate spatiotemporal data from Function-2\n")
cat("Press 8 to generate spatiotemporal Brightness data\n")

data_name <- as.numeric(readline(prompt = "Enter your choice: "))

if(data_name == 1) 
	{
	
	source("Spatial_Models/Codes/spatial_data_simulation_from_CAR_model.R")
	
	}

if(data_name == 2) 
	{
	
	source("Spatial_Models/Codes/spatial_data_simulation_from_nonstationary_covariance_model.R")
	
	}

if(data_name == 3) 
	{
	
	source(paste0("Spatial_Models/Codes/spatial_data_simulation_from_Function_1_on_irregular_grid.R"))
	
	}

if(data_name == 4) 
	{
	
	source(paste0("Spatial_Models/Codes/spatial_data_simulation_from_Function_1_on_large_regular_grid.R"))
	
	}

if(data_name == 5) 
	{
	
	source("Spatial_Models/Codes/US_median_home_value_data.R")
	
	}

if(data_name == 6) 
	{
	
	source("Spatiotemporal_Models/Codes/spatiotemporal_data_simulation_from_ARCAR.R")
	
	}

if(data_name == 7) 
	{
	
	source("Spatiotemporal_Models/Codes/spatiotemporal_data_simulation_from_Function_2.R")
	
	}

if(data_name == 8) 
	{
	
	source("Spatiotemporal_Models/Codes/Aggregation_Brightness_data.R")
	
	}