############################################################################################
########################		Output     #################################################
############################################################################################

## Output File:

## "memory_assessment_using_batchwise_computation_with_batch_size_500.Rdata": This file includes a dataframe called "output_batchwise_computation". The first column indicates the grid size, the second column specifies the neighborhood structure, and the final column reports the peak memory usage during the eigenpair computation.

## Output File Location:
##   - "Memory_assessment/"

################################################################################################################
#####################     Memory assessment     ################################################################
################################################################################################################

set.seed(7777)

library(Matrix)
library(RSpectra)
library(spdep)
library(peakRAM)

####################################################################################
####################################################################################

batch_size = 500

constant <- c(1.05, 2.05)

grid_size_all = c(150, 200)

n_neighbor = c("first-order", "second-order")

output_batchwise_computation = as.data.frame(matrix(NA, length(n_neighbor)*length(grid_size_all), 3))

names(output_batchwise_computation) = c("Grid size", "Neighborhood", "Peak Memory Batchwise Computation")

for(size in 1:length(grid_size_all))
	
	{
	
	for (neighbor in 1:length(n_neighbor))
		{
		
		grid_size = grid_size_all[size]
	
		unique_value <- grid_size + 1

		################################################################################################################

		## location matrix creation

		x_loc <- seq(0, 1, length.out = unique_value)[-unique_value] + 1/(2*(unique_value-1))

		x_dist <- x_loc[2] - x_loc[1]

		y_loc <- seq(0, 1, length.out = unique_value)[-unique_value] + 1/(2*(unique_value-1))

		y_dist <- y_loc[2] - y_loc[1]

		location <- unname(as.matrix(expand.grid(x_loc, y_loc)))

		S <- nrow(location)

		################################################################################################################

		W_list = dnearneigh(location, d1 = 0, d2 = constant[neighbor]*sqrt(x_dist^2 + y_dist^2))

		W_plus = sapply(W_list, length)

		## Laplacian matrix creation 

		DW_minus_W <- sparseMatrix(i = c(1:S, rep(1:S, W_plus)), j = c(1:S, unlist(W_list)), x= c(W_plus, rep(-1, sum(W_plus))))

		## memory and computation time assessment 

		start_time = Sys.time()

		memory_assessment <- peakRAM(for(ram in 1){ ## running a loop so that eig_output can also be stored

		# compute the maximum eigenvalue
	
		max_eig_value <- eigs_sym(A = DW_minus_W, k = 1, which = "LM", sigma = NULL, opts = list(ncv = 100), lower = TRUE)$values

		## Consider the following matrix

		c1 = (max_eig_value + 0.1)
		A1 = DW_minus_W
		diag(A1) = diag(A1) - c1

		## Remember that A - cI has eigenvalues lambda1 - c, lambda2 - c, ..., lambdan - c with same eigenvectors

		## Since c > lambda_max, all eigenvalues of A1 are negative now

		## first batch of k0 smallest nonzero eigenvalues

		Temp =  eigs_sym(A1, k = batch_size, "LM")
		
		eig_values_transformed = Temp$values
	
		eig_values = Temp$values + c1
	
		eig_vectors = Temp$vectors

		####################################################################################
		####################################################################################

		error_threshold <- 0.0001	## approximation error for g-inverse

		lambda_S <- max_eig_value 

		lambda_2 <- tail(eig_values, 2)[1]

		lambda_k_plus_1 <- 1/ ( 1/lambda_S + 2*error_threshold/lambda_2 )

		####################################################################################
		####################################################################################

		out_02 = list()
		out_02$values= eig_values
		out_02$vectors = eig_vectors

		## next batch of k0 smallest nonzero eigenvalues

		xx = 0
		while (max(eig_values) < lambda_k_plus_1){

		xx = xx + 1

		i = 1
		A_temp = eig_values_transformed[i]*outer(eig_vectors[,i], eig_vectors[,i])

		for(i in 2:(batch_size)) A_temp = A_temp + eig_values_transformed[i]*outer(eig_vectors[,i], eig_vectors[,i])

		A1 = A1 - A_temp

		Temp =  eigs_sym(A1, k = batch_size, "LM")

		eig_values_transformed = Temp$values
		eig_values = Temp$values + c1
		eig_vectors = Temp$vectors

		out_02$values = c(eig_values, out_02$values)
		out_02$vectors = cbind(eig_vectors,out_02$vectors)

		}

		})

		end_time = Sys.time()

		memory_assessment$computation_time = round(as.numeric(difftime(end_time, start_time, units = "mins")), 3)

		output_batchwise_computation[(size-1)*length(n_neighbor) + neighbor, ] = c(paste0(grid_size, "X", grid_size), n_neighbor[neighbor], round(memory_assessment$Peak_RAM_Used_MiB))
		
		}
	}

save(output_batchwise_computation, file = paste0("Memory_assessment/memory_assessment_using_batchwise_computation_with_batch_size_", batch_size, ".Rdata"))

####################################################################################
####################################################################################
