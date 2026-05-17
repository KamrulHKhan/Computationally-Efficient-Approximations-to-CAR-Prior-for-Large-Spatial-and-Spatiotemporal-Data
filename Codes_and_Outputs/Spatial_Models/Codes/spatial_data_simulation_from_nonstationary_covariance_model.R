############################################################################################
########################		output     ##################################################
############################################################################################

## The code generates two outputs:

## 1. "simulated_spatial_data_list_using_nonstationary_model.Rdata": This file contains a list named "simulated_data", which has two components:
##   - The first component is a 40000x2 location matrix with its rows representing the coordinates of pixel centers.
##   - The second component is a 40000x1 matrix containing the simulated spatial data.
## 	 - The last three components named beta, sigma2, and tau2 are scalars that contain the values of the corresponding parameters used to simulate the data..

## 2. "correlation_matrix_for_nonstationary_model.Rdata":  
##   - This file contains a 40000x40000 correlation matrix named "NS.correlation.matrix". 

## 3. "correlation_matrix_eigen_decomposition_for_nonstationary_model.Rdata": This file contains a list named "eig_output", which has two components: 
##   - The first component is a vector of size 40000 containing the eigen values.
##   - The second component is a 40000x40000 matrix containing the eigenvectors.

## 4. "simulated_spatial_data_plot_using_nonstationary_model.pdf":  
##   This file includes a spatial plot visualizing the above simulated data. 

## File Location:
##   - "Spatial_Models/Simulation_Studies/Nonstationary_data/"

######################################################################################################
##########  spatial data simulation using nonstationary covariance model  ############################
######################################################################################################

set.seed(123456)

## specify path
folder_path = "Spatial_Models/Simulation_Studies/Nonstationary_data/"

library(Matrix)
library(DAAG)
library(spdep)	
library(ggplot2)
library(GPvecchia)

## how many datasets to simulate
n_simulation <- 1

## specify grid size
S_unique =  201 ## number of locations will be (S_unique-1)^2

## specify the spatial domain
y.min = 0
y.max = 5
x.min = 0
x.max = 5

x_loc = seq(x.min, x.max, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

x_dist= x_loc[2] - x_loc[1]

y_loc = seq(y.min, y.max, length.out = S_unique)[-S_unique] + 1/(2*(S_unique-1))

y_dist= y_loc[2] - y_loc[1]

sim.locations = expand.grid(x_loc, y_loc)

S = nrow(sim.locations)

############################################################################################################################
############################################################################################################################

## parameters values

beta0 <- 1 ## intercept

sigma2 <- 1 ## nugget variance

tau2 <- 1 ## spatial variance

#############################################################################################################################
#############################################################################################################################

## spatial part

if(file.exists(paste(folder_path, "correlation_matrix_eigen_decomposition_for_nonstationary_model.Rdata",sep="")))
    {
	
    load(paste(folder_path,"correlation_matrix_eigen_decomposition_for_nonstationary_model.Rdata",sep=""))
    
	} else {

	## modifying source codes from convoSPAT R package

	N.mc.x = 3
	N.mc.y = 3
	N.mc = N.mc.x*N.mc.y

	lam1.coef = c(-1.3, 0.5, -0.6)
	lam2.coef = c(-1.4, -0.1, 0.2)
	logit.eta.coef = c(0, -0.15, 0.15)

	  #=======================================
	  # mixture component knot locations
	  mc.x <- seq(from = x.min + 0.5*(x.max - x.min)/N.mc.x, to = x.max - 0.5*(x.max - x.min)/N.mc.x, length = N.mc.x )
	  mc.y <- seq(from = y.min + 0.5*(y.max - y.min)/N.mc.y, to = y.max - 0.5*(y.max - y.min)/N.mc.y, length = N.mc.y )
	  mc.locations <- expand.grid( mc.x, mc.y )
	  mc.locations <- matrix(c(mc.locations[,1], mc.locations[,2]), ncol=2, byrow=F)

	  #=======================================
	  # mixture component kernels
	  lam1.vec <- lam2.vec <- logit.eta.vec <- rep(0,dim(mc.locations)[1])

	  lam1.vec <- exp(lam1.coef[1] + lam1.coef[2]*mc.locations[,1] + lam1.coef[3]*mc.locations[,2])
	  lam2.vec <- exp(lam2.coef[1] + lam2.coef[2]*mc.locations[,1] + lam2.coef[3]*mc.locations[,2])
	  logit.eta.vec <- logit.eta.coef[1] + logit.eta.coef[2]*mc.locations[,1] + logit.eta.coef[3]*mc.locations[,2]
	  eta.vec <- (pi/2)*(exp(logit.eta.vec)/(1 + exp(logit.eta.vec)))

	  mc.kernels <- array(NA, dim=c(2,2,dim(mc.locations)[1]))
	  
	  for(i in 1:dim(mc.locations)[1])
	  {
		Pmat <- matrix(c(cos(eta.vec[i]),-sin(eta.vec[i]),sin(eta.vec[i]),cos(eta.vec[i])),nrow=2,byrow=T)
		Dmat <- diag(c(lam1.vec[i],lam2.vec[i]))

		mc.kernels[,,i] <-  Pmat %*% Dmat %*% t(Pmat)
	  }

	  #=======================================

	# Set the tuning parameter, if not specified
	lambda.w <- ( 0.5*sqrt(sum((mc.locations[1,] - mc.locations[2,])^2)) )^2

	# Calculate the weights for each observed location

	Weights <- matrix(NA, S, N.mc)
	for(i in 1:S){
	  for(j in 1:N.mc){
		Weights[i,j] <- exp(-sum((sim.locations[i,] - mc.locations[j,])^2)/(2*lambda.w))
	  }
	  # Normalize the weights
	  Weights[i,] <- Weights[i,]/sum(Weights[i,])
	}

	# Calculate the kernel ellipses
	kernel.ellipses <- array(0, dim=c(2,2,S))

	for(i in 1:S){
	  for(j in 1:N.mc){
		kernel.ellipses[,,i] <- kernel.ellipses[,,i] + Weights[i,j]*mc.kernels[,,j]
	  }
	}

	Scale.mat <- matrix(rep(NA, S^2), nrow=S)
	Dist.mat <- matrix(rep(NA, S^2), nrow=S)

	# Calculate the elements of the observed correlations matrix.
	for(i in 1:S)
	{

	  # Diagonal elements
	  Kerneli <- kernel.ellipses[,,i]
	  det_i <- Kerneli[1,1]*Kerneli[2,2] - Kerneli[1,2]*Kerneli[2,1]

	  Scale.mat[i,i] <- 1
	  Dist.mat[i,i] <- 0

	  Ui <- chol(Kerneli)

	  if(i < S)
	  {
		for(j in (i+1):S)
		{ # Off-diagonal elements

		  Kernelj <- kernel.ellipses[,,j]
		  det_j <- Kernelj[1,1]*Kernelj[2,2] - Kernelj[1,2]*Kernelj[2,1]

		  avg_ij <- 0.5 * (Kerneli + Kernelj)
		  Uij <- chol(avg_ij)
		  det_ij <- avg_ij[1,1]*avg_ij[2,2] - avg_ij[1,2]*avg_ij[2,1]
		  vec_ij <- backsolve(Uij, matrix(sim.locations[i,]-sim.locations[j,],ncol=1), transpose = TRUE)

		  Scale.mat[i,j] <- sqrt( sqrt(det_i*det_j) / det_ij )
		  Dist.mat[i,j] <- sqrt(sum(vec_ij^2))

		  Scale.mat[j,i] <- Scale.mat[i,j]
		  Dist.mat[j,i] <- Dist.mat[i,j]
		}
	  }
	}

	## construct the unscaled correlation matrix using matern function
	kappa = 2.5 ## sommothness parameter of matern function
	Unscaled.correlation.matrix <- MaternFun(Dist.mat, covparms = c(1,1,kappa))
	NS.correlation.matrix <- Scale.mat*Unscaled.correlation.matrix
	print("correlation matrix generation complete")
	save(NS.correlation.matrix, file = paste(folder_path,"correlation_matrix_for_nonstationary_model.Rdata",sep=""))

	eig_output <- eigen(NS.correlation.matrix, symmetric = TRUE)
	print("eigen decomposition complete")
	save(eig_output, file = paste(folder_path,"correlation_matrix_eigen_decomposition_for_nonstationary_model.Rdata",sep=""))
	
	}
#############################################################################################################################
#############################################################################################################################

print(date())
## data simulation

sqrt_NS_correlation_matrix = t(eig_output$vectors)*(sqrt(eig_output$values))
data_list <- list()

for(i in 1:n_simulation) 
	{
	
	spatial_part <- colSums( sqrt_NS_correlation_matrix*(sqrt(tau2)*rnorm(S)) )

    set.seed(268+i)
	data_list[[i]] <-  beta0 + spatial_part + sqrt(sigma2)*rnorm(S)

    print(paste("data dimension = ", nrow(sim.locations)," by ", ncol(sim.locations), sep="" ))
    
    ## plot the data
    
    pdf(paste(folder_path,"simulated_spatial_data_plot_using_nonstationary_model.pdf",sep=""), height = 6, width = 6.6)

    data_location <- data.frame(cbind(sim.locations, data_list[[i]]))

    names(data_location) <- c("longitude", "lattitude", "Data")

    g.col<- (colorRampPalette(c("blue", "cyan", "orange", "yellow", "darkolivegreen1", "forestgreen","red", "red4")))(1000)

    color_bar_range <- range(data_location$Data)

    pp <- ggplot(data_location, aes(longitude, lattitude)) +
            geom_raster(aes(fill = Data))+
            scale_fill_gradientn(colours = g.col, limits = c(color_bar_range[1], color_bar_range[2]), breaks = round(seq(color_bar_range[1]+0.01, color_bar_range[2]-0.01, length.out = 5), 2))+
            theme(axis.title.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
            theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), legend.title = element_blank())+
            guides(fill = guide_colourbar(barheight = 26.5))

    print(pp)

    dev.off()

    
	}

simulated_data = list( location = sim.locations, data = data_list[[1]], beta = beta0, sigma2 = sigma2, tau2 = tau2 )

save(simulated_data, file = paste(folder_path,"simulated_spatial_data_list_using_nonstationary_model.Rdata",sep=""))

