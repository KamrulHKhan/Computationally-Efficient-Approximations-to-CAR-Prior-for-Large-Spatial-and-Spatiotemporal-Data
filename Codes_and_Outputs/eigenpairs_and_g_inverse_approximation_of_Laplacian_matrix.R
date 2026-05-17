############################################################################################
########################		Input     ##################################################
############################################################################################

## The script prompts the user to select one of five options by entering a number (1 to 4) corresponding to different datasets or functions:

## 1: Spatial Function-1  
## 2: Spatial Function-2  
## 3: US median home value data  
## 4: Spatiotemporal Function-3  

## Based on the user's selection ("data_name"), the script loads the corresponding list of region id numbers for neighbors ("W_list"). It then calculates the eigenpairs and the generalized inverse of the Laplacian matrix using stretch approximation, based on the neighborhood matrix derived from "W_list".

############################################################################################
########################		Output     ##################################################
############################################################################################

## The script generates and saves the following outputs based on the selected dataset:

## 1. "4000_eigenpairs_of_Laplacian_matrix_for_{dataname}.Rdata": This file contains a list "eig_output" with two components:
##    (i) A vector containing the eigenvalues of the Laplacian matrix.
##    (ii) A matrix containing the corresponding eigenvectors.

## 2. "diagonal_entries_of_inverse_Laplacian_matrix_with_error_threshold_0.0001_for_{dataname}.Rdata": This file contains a vector that holds the diagonal entries of the generalized inverse of the Laplacian matrix, calculated using stretch approximation.

## In both outputs "{dataname}" should be replaced with the appropriate dataset name based on the input number:
##   - "Function_1_from_irregular_grid" for input "1"
##   - "Function_1_from_regular_grid" for input "2"
##   - "US_median_home_value_data" for input "3"
##   - "Function_2" for input "4"


## File Location:
##   - For input "1" and "2": "Spatial_Models/Simulation_Studies/Function_1/"
##   - For input "3": "Spatial_Models/Real_Data_Analysis/"
##   - For input "4": "Spatiotemporal_Models/Simulation_Studies/Function_2/"

################################################################################################################
###############    Eigenpairs and g-inverse approximation of Laplacian matrix Calculation     ##################
################################################################################################################

set.seed(7777)

## Loading necessary packages
library(Matrix)
library(RSpectra)
library(DAAG)

m_0 <- 4000

cat("Press 1 for spatial data from Function-1 on irregular grid\n")
cat("Press 2 for spatial data from Function-1 on large, regular grid\n")
cat("Press 3 for US median home value data\n")
cat("Press 4 for spatiotemporal data from Function-2\n")

data_name <- as.numeric(readline(prompt = "Enter your choice: "))

if(data_name == 1) 
	{

	load(paste0("Spatial_Models/Simulation_Studies/Function_1/W_list_Function_1_from_irregular_grid.Rdata"))
	
	}

if(data_name == 2) 
	{

	load(paste0("Spatial_Models/Simulation_Studies/Function_1/W_list_Function_1_from_regular_grid.Rdata"))
	
	}

if(data_name == 3) {
	
	load("Spatial_Models/Real_Data_Analysis/W_list_US_median_home_value_data.Rdata")	

	}

if(data_name == 4) {
	
	load("Spatiotemporal_Models/Simulation_Studies/Function_2/W_list_Function_2.Rdata")
	
	}

S = length(W_list)

W_plus = sapply(W_list, length)

DW_minus_W <- sparseMatrix(i = c(1:S, rep(1:S, W_plus)), j = c(1:S, unlist(W_list)), x= c(W_plus, rep(-1, sum(W_plus))))

print(date())
	
start_time <- Sys.time()
	
eig_output <- eigs_sym(A = DW_minus_W, k = m_0, which = "LM", sigma = -0.001, opts = list(ncv = 3*m_0), lower = TRUE)

end_time <- Sys.time()

print(date())

eig_output$computation_time = round(as.numeric(difftime(end_time, start_time, units = "mins")), 3)

eigen_value_all <- eig_output$values[rev(1:m_0)]

eigen_vector_all <- eig_output$vectors[ , rev(1:m_0)]

lambda_2 <- eigen_value_all[2]

print(date())

max_eig_output <- eigs_sym(A = DW_minus_W, k = 1, which = "LM", sigma = NULL, opts = list(ncv = 100), lower = TRUE)

print(date())

max_eig_value <- max_eig_output$values

print(paste0("max_eig_value = ", max_eig_value) )

if(length (max_eig_value) == 0) {
	
	stop("### Need to Calculate Maximum Eigen Value ###")
	
	} else {
	
	error_threshold <- 0.0001	## approximation error for g-inverse

	lambda_S <- max_eig_value 

	lambda_m0_bound <- 1/ ( 1/lambda_S + 2*error_threshold/lambda_2 )

	print(paste0("lambda_m0_bound = ", lambda_m0_bound) )

	if (max(eigen_value_all) < lambda_m0_bound) 
		{

		stop("### Need more eigenpairs to calculate g-inverse ###
			  ### Cannot calculate g-inverse ###")
		
		} else {

		k_0_ginv <- sum(eigen_value_all < lambda_m0_bound)
		
		print(paste0("k_0_ginv = ", k_0_ginv) )
		
		sigma_inv <- 0.5*( 1/eigen_value_all[k_0_ginv + 1] + 1/max_eig_value )

		eigen_value <- eigen_value_all[1:k_0_ginv]
		
		eigen_vector <- eigen_vector_all[ , 1:k_0_ginv]
		
		diag_inv_DW_minus_W <- sigma_inv - sigma_inv*(eigen_vector[ , 1]^2) + colSums( t(eigen_vector[ , -1]^2)*(1/eigen_value[-1] - sigma_inv) )

	if(data_name == 1) {
		save(eig_output, file = paste0("Spatial_Models/Simulation_Studies/Function_1/", m_0, "_eigenpairs_of_Laplacian_matrix_for_Function_1_from_irregular_grid.Rdata"))	
		
		save(diag_inv_DW_minus_W, file = paste0("Spatial_Models/Simulation_Studies/Function_1/diagonal_entries_of_inverse_Laplacian_matrix_with_error_threshold_", error_threshold, "_for_Function_1_from_irregular_grid.Rdata"))
		}

	if(data_name == 2) {
		save(eig_output, file = paste0("Spatial_Models/Simulation_Studies/Function_1/", m_0, "_eigenpairs_of_Laplacian_matrix_for_Function_1_from_regular_grid.Rdata"))	
		
		save(diag_inv_DW_minus_W, file = paste0("Spatial_Models/Simulation_Studies/Function_1/diagonal_entries_of_inverse_Laplacian_matrix_with_error_threshold_", error_threshold, "_for_Function_1_from_regular_grid.Rdata"))
		}
		
	if(data_name == 3) {
		save(eig_output, file = paste0("Spatial_Models/Real_Data_Analysis/", m_0, "_eigenpairs_of_Laplacian_matrix_for_US_median_home_value_data.Rdata"))

		save(diag_inv_DW_minus_W, file = paste0("Spatial_Models/Real_Data_Analysis/", "diagonal_entries_of_inverse_Laplacian_matrix_with_error_threshold_", error_threshold, "_for_US_median_home_value_data.Rdata"))	
		}
		
	if(data_name == 4) {
		save(eig_output, file = paste0("Spatiotemporal_Models/Simulation_Studies/Function_2/", m_0, "_eigenpairs_of_Laplacian_matrix_for_Function_2.Rdata"))	
		
		save(diag_inv_DW_minus_W, file = paste0("Spatiotemporal_Models/Simulation_Studies/Function_2/", "diagonal_entries_of_inverse_Laplacian_matrix_with_error_threshold_", error_threshold, "_for_Function_2.Rdata"))	
		}
	
	}
}