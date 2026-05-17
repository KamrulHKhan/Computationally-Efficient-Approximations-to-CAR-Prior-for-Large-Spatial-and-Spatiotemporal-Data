############################################################################################
########################		Input     ##################################################
############################################################################################

## Enter your Census API key. You can apply using this link https://api.census.gov/data/key_signup.html

############################################################################################
########################		Output     #################################################
############################################################################################

## Output Files:

## (i) "US_median_home_value_data_uncleaned.Rdata": It is a list named "data_uncleaned" and include all data points including unconnected census tract

## (ii) "US_median_home_value_data_uncleaned.Rdata": It is a list named "data_cleaned" and includes connected census tract as well as geometry of locations that can be used to create the neighborhood matrix

## (iii) "US_median_home_value_data_uncleaned.Rdata": It is a list named "data_for_model" that will be used in all future data analysis. It also includes all significant predictors.

## (iv) "US_median_home_value_data.pdf": Figure 10 in the manuscript.

## Output File Locations:
##   - "Spatial_Models/Real_Data_Analysis/"

################################################################################################################
#####################     Data Analysis     ####################################################################
################################################################################################################

library(tidycensus)
library(tidyverse)
library(spdep)
library(sf)
library(units)
library(corrr)
library(car)
library(Matrix)
library(igraph)
library(dplyr)


if(file.exists("Spatial_Models/Real_Data_Analysis/US_median_home_value_data_uncleaned.Rdata")) 
	{
	
	load(paste0("Spatial_Models/Real_Data_Analysis/US_median_home_value_data_uncleaned.Rdata"))

	} else {
	
	key = readline("Enter your Census API key ")

	five_year <- 2017

	variables_to_get <- c(
		median_value = "B25077_001",
		median_rooms = "B25018_001",
		median_income = "DP03_0062",
		total_population = "B01003_001",
		median_age = "B01002_001",
		pct_college = "DP02_0068P",
		pct_foreign_born = "DP02_0094P",
		pct_white = "DP05_0077P",
		median_year_built = "B25037_001",
		percent_ooh = "DP04_0046P"
		)

	states = c(state.abb[-c(which(state.abb=="AK"), which(state.abb=="HI"))], "DC")

	data_uncleaned <- get_acs(
		geography = "tract",
		variables = variables_to_get,
		state = states,
		geometry = TRUE,
		output = "wide",
		key = key,
		year = five_year
		)

	save(data_uncleaned, file = paste0("Spatial_Models/Real_Data_Analysis/US_median_home_value_data_uncleaned.Rdata"))

	}

## removing unnecessary variables 

data_uncleaned_temp <- data_uncleaned %>%
							select(-NAME) %>%
							select(!ends_with("M")) %>%
							rename_with(.fn = ~str_remove(.x, "E$"))

## removing the observations where at least one covariate is NA

covariate_names = colnames(data_uncleaned_temp)[-c(1,2, 12)]

## remove 2800 tracts from 72538 tract where at least one of the covariate is missing

data_cleaned_temp <- data_uncleaned_temp %>%
						filter_at(vars(all_of(covariate_names)), all_vars(!is.na(.)))

## finding the connected observations
if(2<1){
group_connected_components <- data_cleaned_temp %>%
								poly2nb() %>%
								graph_from_adj_list(mode = "all") %>%
								components() %>%
								groups()
}

W_list <- data_cleaned_temp %>%
					poly2nb()

S = length(W_list)

group_connected_components <- graph_from_adj_list(W_list, mode = "all") %>%
								components() %>%
								groups()
								
## 69625 tracts out of 69738 tracts are connected in a sigle graph. So, consider only this large connected graph.

## selecting the first connected observations and add necessary variables

data_cleaned <- data_cleaned_temp %>%
					slice(group_connected_components[[1]]) %>%
					mutate(pop_density = total_population / as.numeric(set_units(			st_area(.), "1/km2")),
						   median_structure_age = five_year - 2 - median_year_built,
						   location = st_coordinates(st_centroid(geometry)))  			
						   
save(data_cleaned, file = paste0("Spatial_Models/Real_Data_Analysis/US_median_home_value_data_cleaned.Rdata"))

####################################################################################
####################################################################################

range_color_bar <- range(log(data_cleaned$median_value), na.rm = TRUE)
breaks_color_bar <- round(seq(range_color_bar[1], range_color_bar[2], length.out = 5), 2)

mhv_map_log_all <- ggplot(data_cleaned, aes(fill = log(median_value))) + 
  geom_sf(color = NA) + 
  scale_fill_continuous(type = "viridis", na.value="red", limits = c(range_color_bar[1] - 0.01, range_color_bar[2] + 0.01), breaks = breaks_color_bar) +
  theme_void() + 
  labs(fill = "Median home\nvalue (log)")

mhv_map_log_all

pdf(paste0("Spatial_Models/Real_Data_Analysis/US_median_home_value_data.pdf"), height = 5, width = 8)

mhv_map_log_all

dev.off()

####################################################################################
####################################################################################

## Regression model

## response variable

y <- log(data_cleaned$median_value)

## X matrix creation

covariate_1 <- cbind(data_cleaned$median_rooms, data_cleaned$total_population, data_cleaned$median_age, data_cleaned$median_income, data_cleaned$pct_college, data_cleaned$pct_foreign_born, data_cleaned$pct_white, data_cleaned$percent_ooh, data_cleaned$pop_density, data_cleaned$median_structure_age)

colnames(covariate_1) = c("median_rooms", "total_population", "median_age", "median_income", "pct_college", "pct_foreign_born", "pct_white", "percent_ooh", "pop_density",  "median_structure_age")

covariate_all = data.frame(covariate_1)

## standardize the X matrix 

for(i in 1:ncol(covariate_1)) covariate_1[ , i] = (covariate_1[ , i] - min(covariate_1[ , i]))/(max(covariate_1[ , i]) - min(covariate_1[ , i]))

data_reg_model = data.frame(covariate_1)
data_reg_model$y = y

model1 <- lm(y ~ ., data = data_reg_model)

multicollinearity = vif(model1)

max_multicollinearity = max(multicollinearity)

## max VIF: total_population = 40.098

while(max_multicollinearity > 5)
	{
	
	data_reg_model = data_reg_model[ , -which.max(multicollinearity)]
	
	model1 <- lm(y ~ ., data = data_reg_model)

	multicollinearity = vif(model1)

	max_multicollinearity = max(multicollinearity)

	}

insignificant_covariate =  names(which(summary(model1)$coefficients[-1,4]>0.05))

## pop_density is insignificant because P-value = 0.285

while(length(insignificant_covariate) > 0)
	{

	data_reg_model <- data_reg_model %>%
							select(-insignificant_covariate)

	model1 <- lm(y ~ ., data = data_reg_model)

	insignificant_covariate =  names(which(summary(model1)$coefficients[-1,4]>0.05))

	}

covariate <- covariate_all %>%
							select(names(data_reg_model[ , -ncol(data_reg_model)]))

covariate = as.matrix(covariate)
	
####################################################################################
####################################################################################

data_for_model <- list(median_value = data_cleaned$median_value, covariate = covariate, location = data_cleaned$location, geometry = data_cleaned$geometry)

save(data_for_model, file = paste0("Spatial_Models/Real_Data_Analysis/US_median_home_value_data.Rdata"))

####################################################################################
####################################################################################
