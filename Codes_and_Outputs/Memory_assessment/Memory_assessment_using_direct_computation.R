############################################################################################
########################		Output     #################################################
############################################################################################

## Output File:

## "memory_assessment_using_direct_computation_with_4000_eigenpairs.Rdata": This file includes a dataframe called "output_direct_computation". The first column indicates the grid size, the second column specifies the neighborhood structure, and the final column reports the peak memory usage during the eigenpair computation.

## Output File Location:
##   - "Memory_assessment/"

################################################################################################################
#####################     Memory assessment     ################################################################
################################################################################################################

set.seed(7777)

library(Matrix)
library(RSpectra)
library(DAAG)
library(spdep)
library(peakRAM)

m_0 <- 4000

constant <- c(1.05, 2.05)

grid_size_all = c(150, 200)

n_neighbor = c("first-order", "second-order")

output_direct_computation = as.data.frame(matrix(NA, length(n_neighbor)*length(grid_size_all), 3))

names(output_direct_computation) = c("Grid size", "Neighborhood", "Peak Memory Direct Computation")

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

		memory_assessment <- peakRAM(for(ram in 1)
			{ ## running a loop so that eig_output can also be stored

			## eigen_decomposition

			eig_output <- eigs_sym(A = DW_minus_W, k = m_0, which = "LM", sigma = -0.001, opts = list(ncv = 3*m_0), lower = TRUE)

			})

		end_time = Sys.time()

		memory_assessment$computation_time = round(as.numeric(difftime(end_time, start_time, units = "mins")), 3)

		output_direct_computation[(size-1)*length(n_neighbor) + neighbor, ] = c(paste0(grid_size, "X", grid_size), n_neighbor[neighbor], round(memory_assessment$Peak_RAM_Used_MiB))
		
		}
	}

save(output_direct_computation, file = paste0("Memory_assessment/memory_assessment_using_direct_computation_with_", m_0, "_eigenpairs.Rdata"))

