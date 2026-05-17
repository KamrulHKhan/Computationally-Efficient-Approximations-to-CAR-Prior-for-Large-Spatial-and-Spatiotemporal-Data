############################################################################################
########################		Description     ############################################
############################################################################################

##http://www.statsathome.com/2018/10/27/sampling-from-the-singular-normal/

## The spatial data is simulated using CAR model following insturctions mentioned in the above link

############################################################################################
########################		output     ##################################################
############################################################################################

## (i)"simulated_spatiotemporal_data_list_using_ARCAR_model.Rdata": This file contains a list named "simulated_data," which includes five components:
##   - "location": A 40000x2 matrix representing the coordinates of pixel centers.
##   - "data": A sublist in which each element consists of a 40000X50 matrix that stores spatiotemporal data simulated using the ARCAR model.
##   - "beta": Stores the true value of the intercept used to simulate the data.
##   - "sigma2": Contains the true value of the nugget variance used in the data simulation.
##   - "tau2": Holds the true value of the spatial variance used to simulate the data from the ARCAR model.
##   - "eta": Holds the true value of the spatiotemporal correlation coefficient used to simulate the data from the ARCAR model.


## (ii) "eigenpairs_of_Laplacian_matrix_for_spatiotemporal_parameter_estimation.Rdata": This file contains a list "eig_output" with two components:
##   - A vector containing the eigenvalues of the Laplacian matrix.
##   -  A matrix containing the corresponding eigenvectors.

## (iii) "diagonal_entries_of_inverse_Laplacian_matrix_for_spatiotemporal_parameter_estimation.Rdata": This file contains a vector that holds the diagonal entries of the generalized inverse of the Laplacian matrix.

## File Location:
##   - "Spatiotemporal_Models/Simulation_Studies/Parameter_Estimation/"

######################################################################################################
##################    spatial data simulation using ARCAR model    #####################################
######################################################################################################

start_time <- Sys.time()

set.seed(123456)

library(Matrix)
library(DAAG)
library(spdep)	

n_simulation <- 30

constant = 1.05

S_unique = 201

Time = 50

x_loc = seq(0, 1, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

x_dist= x_loc[2] - x_loc[1]

y_loc = seq(0, 1, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

y_dist= y_loc[2] - y_loc[1]

location = expand.grid(x_loc, y_loc)

S = nrow(location)

#####################################################################################################################################
#####################################################################################################################################

## parameters values

beta0 <- 1  ## intercept

sigma2 <- 1 ## nugget variance

tau2 <- 1 ## spatial variance

eta <- 0.6 ## spatiotemporal correlation coefficient
	
#####################################################################################################################################
#####################################################################################################################################

## spatial part

if(file.exists("Spatiotemporal_Models/Simulation_Studies/Parameter_Estimation/eigenpairs_of_Laplacian_matrix_for_spatiotemporal_parameter_estimation.Rdata")) 
	{

	load("Spatiotemporal_Models/Simulation_Studies/Parameter_Estimation/eigenpairs_of_Laplacian_matrix_for_spatiotemporal_parameter_estimation.Rdata")

	} else {

	W_list = dnearneigh(location, d1 = 0, d2 = constant*sqrt(x_dist^2 + y_dist^2))

	W_plus <- sapply(W_list, length)

	DW_minus_W <- sparseMatrix(i = c(1:S, rep(1:S, W_plus)), j = c(1:S, unlist(W_list)), x= c(W_plus, rep(-1, sum(W_plus))))

	print(date())

	start_time <- Sys.time()

	eig_output <- eigen(DW_minus_W, symmetric = TRUE)

	end_time <- Sys.time()

	print(date())

	eig_output$computation_time = round(as.numeric(difftime(end_time, start_time, units = "mins")), 3)

	save(eig_output, file = "Spatiotemporal_Models/Simulation_Studies/Parameter_Estimation/eigenpairs_of_Laplacian_matrix_for_spatiotemporal_parameter_estimation.Rdata")

	diag_inv_DW_minus_W <- colSums( t(eig_output$vectors[ ,-S]^2)*(1/eig_output$values[-S]) )

	save(diag_inv_DW_minus_W, file = "Spatiotemporal_Models/Simulation_Studies/Parameter_Estimation/diagonal_entries_of_inverse_Laplacian_matrix_for_spatiotemporal_parameter_estimation.Rdata")

	}

sqrt_covariance_matrix_CAR <- t(t(eig_output$vectors[ ,-S])*(1/sqrt(eig_output$values[-S])))

data_list <- list()

for(i in 1:n_simulation) 
	{
	
	spatiotemporal_part <- matrix(-9999, S, Time+1)
		
	spatiotemporal_part[ , 1] <- sqrt_covariance_matrix_CAR%*%(sqrt(tau2/(1 - eta^2))*rnorm(S-1))
		
	for(t in 1:Time)
		{
		
		u_mat <- sqrt_covariance_matrix_CAR%*%(sqrt(tau2)*rnorm(S-1))
			
		spatiotemporal_part[ , t+1] <- eta*spatiotemporal_part[ , t] + u_mat
			
		}

	data_list[[i]] <-  beta0 + spatiotemporal_part[ , -1] + sqrt(sigma2)*matrix(rnorm(S*Time), S, Time)

	}

simulated_data = list(location = location, data = data_list, beta = beta0, sigma2 = sigma2, tau2 = tau2, eta = eta)

save(simulated_data, file = paste0("Spatiotemporal_Models/Simulation_Studies/Parameter_Estimation/simulated_spatiotemporal_data_list_using_ARCAR_model.Rdata"))

#####################################################################################################################################
