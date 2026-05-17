############################################################################################
########################		Output     ##################################################
############################################################################################

## Table_A.6.1_stretch_approximation_of_E0_sensitivity_analysis: This file contains Table A.6.1 in the Appendix.

## File location
##   - "Memory_assessment/"

################################################################################################################
###############    Eigenpairs and g-inverse approximation of Laplacian matrix Calculation     ##################
################################################################################################################


set.seed(7777)

library(spdep)	
library(Matrix)

grid_size_all = c(150, 200)

n_neighbor = c("first-order", "second-order")

error_threshold_all = c(0.01, 0.001, 0.0001)

n_neighbor_number = c(8, 24)

grid_neighbor = expand.grid(grid_size_all, n_neighbor_number)

constant_all <- c(1.05, 2.05)

required_eigen_pairs = as.data.frame(matrix(NA,  length(error_threshold_all) + 1, length(n_neighbor)*length(grid_size_all)))
names(required_eigen_pairs) = rep(grid_size_all, each = 2)
required_eigen_pairs[1, ] = n_neighbor
rownames(required_eigen_pairs)[2:(length(error_threshold_all) + 1)] = error_threshold_all

for(size in 1:length(grid_size_all))
	
	{
	
	S = grid_size_all[size]^2
	
	for (neighbor in 1:length(n_neighbor))
		{
		
		if(file.exists(paste0("Memory_assessment/eigenvalues_eigenvectors_for_",S, "_by_",S,"_", n_neighbor_number[neighbor],"_neighborhood_matrix.Rdata"))) 
			{
	print("exist")
			load(paste0("Memory_assessment/eigenvalues_eigenvectors_for_",S, "_by_",S,"_", n_neighbor_number[neighbor],"_neighborhood_matrix.Rdata"))
			
			} else {
	print("computing eigenpairs")
			constant = constant_all[neighbor]

			S_unique = grid_size_all[size] + 1

			x_loc = seq(0, 1, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

			x_dist= x_loc[2] - x_loc[1]

			y_loc = seq(0, 1, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

			y_dist= y_loc[2] - y_loc[1]

			location = expand.grid(x_loc, y_loc)

			S = nrow(location)
			
			W_list = dnearneigh(location, d1 = 0, d2 = constant*sqrt(x_dist^2 + y_dist^2))
print(c(neighbor, constant))
			W_plus <- sapply(W_list, length)

			S = length(W_list)

			DW_minus_W <- sparseMatrix(i = c(1:S, rep(1:S, W_plus)), j = c(1:S, unlist(W_list)), x= c(W_plus, rep(-1, sum(W_plus))))

			eig_output <- eigen(DW_minus_W, symmetric = TRUE)

			save(eig_output, file = paste0("Memory_assessment/eigenvalues_eigenvectors_for_",S, "_by_",S,"_", n_neighbor_number[neighbor],"_neighborhood_matrix.Rdata"))	

			}
			
		eigen_value_all <- eig_output$values[rev(1:S)]

		lambda_2 <- eig_output$values[S-1]

		max_eig_value <- eig_output$values[1]

		print(paste0("max_eig_value = ", max_eig_value) )

		for(error in 1:length(error_threshold_all))
			{
			
			error_threshold <- error_threshold_all[error]	## approximation error for g-inverse

			lambda_S <- max_eig_value 

			lambda_m0_bound <- 1/ ( 1/lambda_S + 2*error_threshold/lambda_2 )

			print(paste0("lambda_m0_bound = ", lambda_m0_bound) )

			k_0_ginv <- sum(eigen_value_all < lambda_m0_bound)
	
			print(paste0("k_0_ginv = ", k_0_ginv) )
			
			required_eigen_pairs[error+1, (size-1)*length(n_neighbor) + neighbor] = k_0_ginv + 1

			}
			print(required_eigen_pairs)
		}
		
	}

#save(required_eigen_pairs, file = "Memory_assessment/stretch_approximation_of_E0_sensitivity_analysis.Rdata")

pdf(paste0("Memory_assessment/Table_A.1_stretch_approximation_of_E0_sensitivity_analysis.pdf"), height = 5, width = 7)

grid.arrange(tableGrob(required_eigen_pairs), ncol = 1)

dev.off()
