############################################################################################
########################		Input     ##################################################
############################################################################################

## Functions.R that contains all necessary functions.

## The data file "Brightness_data.Rdata" that contains a list pixel_wise_TC_data consisting of two components:

## (i) The first component is a 2560000x2 location matrix with its rows representing coordinates of the pixel centers from the study area described in Section 2 of the manuscript.

## (ii) The second component contains the spatiotemporal Brightness data in form of a 2560000x120 matrix where first and second dimensions correspond to pixels and time points (months), respectively. The occurrences of NaN within this matrix indicate missing data at those space-time combinations.

## Input File Location:
##   - "Spatiotemporal_Models/Real_data_Analysis/"

############################################################################################
########################		Output     ##################################################
############################################################################################

## The output is "Brightness_data_in_coarse_resolution.Rdata" that contains a list coarse_creation consisting of two components:

## (i) The first component is a 40000x2 location matrix with its rows representing coordinates of the pixel centers after aggregating adjacent 8x8 pixels from the study area described in Section 2 of the manuscript.

## (ii) The second component contains the spatiotemporal Brightness data in form of a 40000x120 matrix where first and second dimensions correspond to aggregated pixels and time points (months), respectively. The occurrences of NaN within this matrix indicate missing data at those space-time combinations.

## Output File Location:
##   - "Spatiotemporal_Models/Real_data_Analysis/"

############################################################################################
############################################################################################
############################################################################################

## loading necessary packages

library(abind)

source("Functions.R")

load("Spatiotemporal_Models/Real_Data_Analysis/Brightness_data.Rdata")

c = 1600			## Number of cells in X coordinate in Brightness data before aggregation 
d = 1600			## Number of cells in Y coordinate in Brightness data before aggregation 
x_merge = 8		## The number of adjacent cells in Brightness data to be aggregated in X coordinate
y_merge = 8		## The number of adjacent cells in Brightness data to be aggregated in Y coordinate

## merging the Brightness features 

coarse_creation = coarse_data_creation(dataset = pixel_wise_brightness_data$Brightness, location = pixel_wise_brightness_data$location, c = c, d = d, x_merge = x_merge, y_merge = y_merge)

save(coarse_creation, file = "Spatiotemporal_Models/Real_Data_Analysis/Brightness_data_in_coarse_resolution.Rdata")
