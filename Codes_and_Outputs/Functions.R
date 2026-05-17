################################################################################################################
#####################     Necessary Functions     ##############################################################
################################################################################################################

################################################################################################################
#####################     ginverse approximation function     ##################################################
################################################################################################################

## Inputs:
## W_list: a list of size S and each entry contains the indexes of the neighbors of that areal unit
## eigen_vectors: a SXk_0 matrix whose columns are the eigen_vectors of the Laplacian matrix
## eigen_values: a vector of length k_0 that contains k_0 smallest eig_values of the Laplacian matrix
## error_threshold: error threshold used to approximate g-inverse of the Laplacian matrix

## output:
## diag_inv_DW_minus_W: a vector of size S that contains the diagonal entries of the g-inverse of the Laplacian matrix

ginverse_approximation <- function(W_list, eigen_vectors, eigen_values, error_threshold = 0.0001)
	
	{

	S = length(W_list)

	W_plus = sapply(W_list, length)

	DW_minus_W <- sparseMatrix(i = c(1:S, rep(1:S, W_plus)), j = c(1:S, unlist(W_list)), x= c(W_plus, rep(-1, sum(W_plus))))

	k_0 = length(eigen_values)
	
	eigen_value_all <- eigen_values[rev(1:k_0)]

	eigen_vector_all <- eigen_vectors[ , rev(1:k_0)]

	lambda_2 <- eigen_value_all[2] ## smallest non-zero eigenvalue

	max_eig_output <- eigs_sym(A = DW_minus_W, k = 1, which = "LM", sigma = NULL, opts = list(ncv = 100), lower = TRUE)

	max_eig_value <- max_eig_output$values

	if(length (max_eig_value) == 0) {
	
		stop("### Need to Calculate Maximum Eigen Value ###")
	
		} else {
	
		lambda_S <- max_eig_value 

		lambda_k_plus_1 <- 1/ ( 1/lambda_S + 2*error_threshold/lambda_2 )

		print(paste0("lambda_k_plus_1 = ", lambda_k_plus_1) )

		if (max(eigen_value_all) < lambda_k_plus_1) 
			{

			stop("### Need more eigen values to calculate g-inverse ###
				  ### Cannot calculate g-inverse ###")
	
			} else {

			k_0_ginv <- sum(eigen_value_all < lambda_k_plus_1)
	
			print(paste0("k_0_ginv = ", k_0_ginv) )
	
			sigma_inv <- 0.5*( 1/eigen_value_all[k_0_ginv + 1] + 1/max_eig_value )

			eigen_value <- eigen_value_all[1:k_0_ginv]
	
			eigen_vector <- eigen_vector_all[ , 1:k_0_ginv]
	
			diag_inv_DW_minus_W <- sigma_inv - sigma_inv*(eigen_vector[ , 1]^2) + colSums( t(eigen_vector[ , -1]^2)*(1/eigen_value[-1] - sigma_inv) )

			return(diag_inv_DW_minus_W)
			
			}

		}

	}

################################################################################################################
#####################     blockwise cross validation position selection	 #######################################
################################################################################################################

single_block_spatial_CV_position <- function(x_grid_size, y_grid_size, x_drop, y_drop, m_cell_x, m_cell_y, n_part_x_axis, n_part_y_axis)
	{
			
	x_grid_start <- floor( seq(x_drop + 1, x_grid_size - x_drop - m_cell_x + 1, length.out = n_part_x_axis) )

	y_grid_start <- floor( seq(y_drop, y_grid_size - y_drop - m_cell_y, length.out = n_part_y_axis) )

	grid_start <- expand.grid(x_grid_start, y_grid_start)
	
	position_all <- list()
	
	for(i in 1:(n_part_x_axis*n_part_y_axis))
		{
		
		x_start_cell_number <- grid_start[i, 1] + ( grid_start[i, 2]:(grid_start[i, 2] + m_cell_y - 1) )*x_grid_size
		
		x_end_cell_number <- x_start_cell_number + m_cell_x - 1		
		
		temp_pos <- c()
		
		for(j in 1:m_cell_y) temp_pos <- c(temp_pos, (x_start_cell_number[j]:x_end_cell_number[j]))
		
		position_all[[i]] <- temp_pos
		
		}
	
	return(position_all)
	
	}

################################################################################################################
################################################################################################################

rmult <- function(p) {which (cumsum(p) > runif(1))[1]}

rtrunc_norm = function(number=1, a, b, mu, sigma2) 
  {
    F_a = pnorm (a, mean = mu, sd = sqrt(sigma2))
    F_b = pnorm (b, mean = mu, sd = sqrt(sigma2))
    x = qnorm((F_a + runif(number)*(F_b - F_a)), mean = mu, sd = sqrt(sigma2))
        return(x)
  }


create_AR1_precision_mat = function(kappa2, eta, total_months)	## Inverse Covariance matrix for AR(1) model
{
cov = rep(0, total_months)
cov[2] = -eta/kappa2
covmat = toeplitz(cov)
diag(covmat) = c(1, rep( (1 + eta^2), (total_months - 2) ), 1)/kappa2
return(covmat)
}

inv_and_logdet.sym = function(A) 
{
  B = chol(A)
  result = list()
  result[[1]] = B
  result[[2]] = chol2inv(B)
  result[[3]] = 2*sum(log(diag(B)))
  return(result)
}

## the coarse_data_creation function merges the x_merge by y_merge adjacent pixels
## input of this function:
## dataset: the spatiotemporal data in form of a SXT matrix where first and second dimensions correspond to pixels and time points, respectively.
## location: the SX2 location matrix where S is the total number of locations
## c: total number of pixels in X coordinate (Longitude) in the data
## d: total number of pixels in Y coordinate (Latitude) in the data
## x_merge: number of adjacent pixels to be merged in X axis
## y_merge: number of adjacent pixels to be merged in Y axis
 
coarse_data_creation = function(dataset, location, c, d, x_merge, y_merge)
{
 
  coarse_location = matrix(0, nrow = 1, ncol = 2)
  colnames(coarse_location) = c("X","Y")
  coarse_data = matrix(NaN, 1, 120)

  for(j in 1:(d/y_merge))
    {
      y_location = which( (location[,2] <= max(location[,2]) - (j-1)*y_merge*30) & (location[,2] > max(location[,2]) - j*y_merge*30) )
      for(i in 1:(c/x_merge))
        {
          x_location = which( (location[,1] >= min(location[,1]) + (i-1)*x_merge*30) & (location[,1] < min(location[,1]) + i*x_merge*30) )
          position = intersect(x_location, y_location)
          coarse_location = rbind(coarse_location, c(mean(location[position,1]), mean(location[position,2])))
          coarse_data = rbind(coarse_data, apply(dataset[position, ], 2, function(x) mean(x, na.rm = TRUE)))
        }
    }
   
coarse_location = coarse_location[-1,]
coarse_data = coarse_data[-1,]
   
coarse_output = list(location = coarse_location, Brightness = coarse_data)
 
return(coarse_output)
}

spatial_missingness_plot = function(locations,dataset,log_scale=F,grey_image=F,titleplot="Spatial Plot",layout_value = c(1,1,1),subplot_name="Plot")
{
    
    spatial_data= SpatialPixelsDataFrame(locations, data.frame(dataset), tolerance=0.01,proj4string=CRS("+proj=longlat +datum=WGS84"))
    
    n_point=6
    n_color = 1000
	
    if (grey_image==TRUE) g.col<-colorRampPalette((c(grey(.999),grey(.90),grey(.8),grey(.7), grey(.5),grey(.0001))))  #colors scheme - grayscale
    if (grey_image==FALSE) g.col<-colorRampPalette(rev(c("blue", "forestgreen","lightgreen", "yellow", "darkgoldenrod","black")))  #colors scheme - color

    if(log_scale==TRUE)
    {
        spatial_data@data[spatial_data@data<=0]=min(spatial_data@data[spatial_data@data>0])
        spatial_data@data=log(spatial_data@data)
        zlim=range(spatial_data@data,na.rm=T)
        at=seq(zlim[1],zlim[2],length.out=n_point)  #log-scaled color key values
	c=seq((min(spatial_data@data)),(max(spatial_data@data)),length.out=n_point)
        l=list(at=c,cex=1,labels=format(round((exp(c) -1),3),format="scientific"))
    }
	   
    if(log_scale==FALSE)
    {
        zlim=range(spatial_data@data,na.rm=T)
        at=seq(zlim[1],zlim[2],length.out=n_point)
        l=list(at=at,cex=1,labels=format(round(at,2),format="scientific"))
    }
    
    p1= spplot(spatial_data,col.regions =g.col(n_color),
    at=seq(min(spatial_data@data),max(spatial_data@data),length.out=n_color), 
    par.strip.text=list(cex=1,font=3),
    par.settings=list(strip.background=list(col="transparent")),aspect=1,
    scales=list(draw=F),
    colorkey=list(height=1,col=g.col(n_color),labels=l),
    sub="",xlab="",ylab="", 
    layout=layout_value,   
    names.attr=subplot_name, main=list(label=titleplot,cex=1))
    
    return(p1)
}

spatial_plot = function(locations,dataset, min_data, max_data, log_scale=F,grey_image=F,titleplot="Spatial Plot",layout_value = c(1,1,1),subplot_name="Plot")
{
    
    spatial_data= SpatialPixelsDataFrame(locations, data.frame(dataset), tolerance=0.01,proj4string=CRS("+proj=longlat +datum=WGS84"))
    
	n_point = 7
	n_color = 1000
	
	if (grey_image==TRUE) g.col<- gray.colors 
	
	if (grey_image==FALSE)
		{	
		g.col<- viridis
		}

    if(log_scale==TRUE)
    {
        spatial_data@data[spatial_data@data<=0]=min(spatial_data@data[spatial_data@data>0])
        spatial_data@data=log(spatial_data@data)
        zlim=range(spatial_data@data,na.rm=T)
        at=seq(zlim[1],zlim[2],length.out=n_point)  #log-scaled color key values
	c=seq((min(spatial_data@data)),(max(spatial_data@data)),length.out=n_point)
        l=list(at=c,cex=1,labels=format(round((exp(c) -1),3),format="scientific"))
    }
	   
    if(log_scale==FALSE)
	{
        zlim= c(min_data, max_data)
 
		at=seq(zlim[1],zlim[2],length.out=n_point)
		l=list(at=at,cex=2,labels=format(round(exp(at),2),format="scientific"))
	}
    
    p1= spplot(spatial_data,col.regions =g.col(n_color), cex = 4, font = 4,
    at=seq(min_data,max_data,length.out=n_color), 
    par.strip.text=list(cex=2,font=4),
    par.settings=list(strip.background=list(col="transparent")),aspect=1,
    scales=list(draw=F),
    colorkey=list(height=1,col=g.col(n_color),labels=l),
    sub="",xlab="",ylab="",
    layout=layout_value,   #uncomment this to fix rows and columns in display
    names.attr=subplot_name, main=list(label=titleplot,cex=4))
    
    return(p1)
}
