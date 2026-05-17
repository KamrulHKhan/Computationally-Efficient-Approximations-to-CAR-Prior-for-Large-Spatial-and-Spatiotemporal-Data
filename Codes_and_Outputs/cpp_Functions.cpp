
// [[Rcpp::depends(RcppArmadillo)]]

#include <RcppArmadillo.h>

#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
arma::vec mvrnorm_chol(arma::vec& m, arma::mat& V) {

    int p = m.n_elem;
    arma::mat R(p, p);     // store Cholesky decomposition of V
    arma::vec mvnsamp(p);  // store a random sample from indep N(0, 1)'s

    /* Perform Cholesky decomposition.  Note: an exception is thrown if
     * decomposition fails.
     */
    R = chol(V, "lower");

    /* Cholesky decomposition with Armadillo option "lower" provides the
     * relation V = RR^{T} so that for independent normal r.v. z:
     *
     *     Var[Rz] = R Var[z] R^{T} = RIR^{T} = RR^{T} = V
     */
    return m + (R * mvnsamp.randn());
}

// [[Rcpp::export]]
arma::uvec findNaN(const arma::vec& vec) {
  std::vector<unsigned int> indices; // Use a vector to dynamically store indices of NaN values
  
  for(unsigned int i = 0; i < vec.n_elem; ++i) {
    if(std::isnan(vec[i])) { // Check if the current element is NaN
      indices.push_back(i); // Add the index to the list if it's NaN
    }
  }
  
  return arma::conv_to<arma::uvec>::from(indices); // Convert the std::vector to arma::uvec before returning
}

// [[Rcpp::export]]
Rcpp::List MSM_MCMC1(arma::vec& y, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::vec& theta, arma::vec& eig_value, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, int nit, int nmc, int nthin) {

int k_0 = V_mat.n_cols;
arma::mat tXX = X.t()*X;
arma::mat tX = X.t();
arma::mat tV_mat = V_mat.t();
arma::vec X_beta = X * beta; 
arma::vec V_theta = V_mat*theta; 

arma::uvec pos_missing = findNaN(y);
arma::vec y_pred;  

double sigma2_post_shape = sigma2_prior_shape + y.n_rows/2.0;
double tau2_post_shape = tau2_prior_shape + k_0/2.0;

arma::vec mean_part = X_beta + V_theta;
if(pos_missing.n_elem > 0){
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y.elem(pos_missing) = y_pred;
}

//during the mcmc, you need to store the simulated parameters, so define storage variables
Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericMatrix theta_store(nmc/nthin, k_0);
Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);

// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of beta is Multivariate Normal
	
 	arma::vec y_beta = y - V_theta;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion *( tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 
	
	// posterior distribution of tau2 is Inverse Gamma
	
	double tau2_post_scale = 1.0/(tau2_prior_rate + sum(eig_value%theta%theta)/2);
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of theta is Multivariate Normal
	
	arma::vec y_theta = residual + V_theta; 		
	arma::vec theta_post_var = 1.0/(1.0/sigma2 + (1.0/tau2)*eig_value);
	arma::vec theta_post_mean = (1.0/sigma2)*(theta_post_var%(tV_mat * y_theta));
	theta = theta_post_mean + arma::sqrt(theta_post_var)%arma::randn(k_0);
	
	V_theta =  V_mat*theta;

	// predict missing values of data
	
	mean_part = X_beta + V_theta;
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y.elem(pos_missing) = y_pred;
	}
		
	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		sigma2_store((iter-nit)/nthin) = sigma2;
		tau2_store((iter-nit)/nthin) = tau2;
		theta_store((iter-nit)/nthin,_) = NumericVector(theta.begin(), theta.end());
		nlog_likelihood_store((iter-nit)/nthin) = y.n_rows*log(sigma2)/2.0 + pow(norm(y - mean_part), 2)/(2.0*sigma2);
		if(pos_missing.n_elem > 0){
			pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		}
	}
}

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(Rcpp::_["beta_draws"] = beta_store,
                          Rcpp::_["sigma2_draws"] = sigma2_store,
						  Rcpp::_["tau2_draws"] = tau2_store,
						  Rcpp::_["theta_draws"] = theta_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration);
}

// [[Rcpp::export]]
Rcpp::List MSM_MCMC(arma::vec& y, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::vec& theta, arma::vec& eig_value, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, int nit, int nmc, int nthin) {

int k_0 = V_mat.n_cols;
arma::mat tXX = X.t()*X;
arma::mat tX = X.t();
arma::mat tV_mat = V_mat.t();
arma::mat tXV = tX * V_mat;
arma::mat tVX = tXV.t();

arma::vec tXy, tVy;
arma::vec tXy_pos_avail, tVy_pos_avail, tXy_pos_missing, tVy_pos_missing;
arma::mat tX_pos_missing, tV_mat_pos_missing;
arma::uvec pos_avail;

arma::vec X_beta = X * beta; 
arma::vec V_theta = V_mat*theta; 

arma::uvec pos_missing = findNaN(y);
arma::vec y_pred;  

double sigma2_post_shape = sigma2_prior_shape + y.n_rows/2.0;
double tau2_post_shape = tau2_prior_shape + k_0/2.0;

arma::vec mean_part = X_beta + V_theta;
if(pos_missing.n_elem > 0){
	
	arma::uvec all = arma::regspace<arma::uvec>(0, tX.n_cols - 1);

	pos_avail = all;
	pos_avail.shed_rows(pos_missing);

	tXy_pos_avail = tX.cols(pos_avail) * y.elem(pos_avail); 
	tVy_pos_avail = tV_mat.cols(pos_avail) * y.elem(pos_avail); 
	
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y.elem(pos_missing) = y_pred;
	
	tX_pos_missing = tX.cols(pos_missing);
	tV_mat_pos_missing = tV_mat.cols(pos_missing);
	
	tXy_pos_missing = tX_pos_missing * y_pred; 
	tVy_pos_missing = tV_mat_pos_missing * y_pred; 

	tXy = tXy_pos_avail + tXy_pos_missing; 
	tVy = tVy_pos_avail + tVy_pos_missing;
	
} else {
	tXy = tX * y; 
	tVy = tV_mat * y; 	
}

//during the mcmc, you need to store the simulated parameters, so define storage variables
Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericMatrix theta_store(nmc/nthin, k_0);
Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);

// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of beta is Multivariate Normal
	
	arma::vec tXy_minus_tXVtheta = tXy - (tXV * theta);
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion * tXy_minus_tXVtheta;
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y - X_beta - V_theta;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 
	
	// posterior distribution of tau2 is Inverse Gamma
	
	double tau2_post_scale = 1.0/(tau2_prior_rate + sum(eig_value%theta%theta)/2);
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of theta is Multivariate Normal
	arma::vec tVy_minus_tVXbeta = tVy - (tVX * beta);
	arma::vec theta_post_var = 1.0/(1.0/sigma2 + (1.0/tau2)*eig_value);
	arma::vec theta_post_mean = (1.0/sigma2)*(theta_post_var%tVy_minus_tVXbeta);
	theta = theta_post_mean + arma::sqrt(theta_post_var)%arma::randn(k_0);
	
	V_theta =  V_mat*theta;

	// predict missing values of data
	
	mean_part = X_beta + V_theta;
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y.elem(pos_missing) = y_pred;

		tXy_pos_missing = tX_pos_missing * y_pred; 
		tVy_pos_missing = tV_mat_pos_missing * y_pred; 

		tXy = tXy_pos_avail + tXy_pos_missing; 
		tVy = tVy_pos_avail + tVy_pos_missing;
	}
		
	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		sigma2_store((iter-nit)/nthin) = sigma2;
		tau2_store((iter-nit)/nthin) = tau2;
		theta_store((iter-nit)/nthin,_) = NumericVector(theta.begin(), theta.end());
		nlog_likelihood_store((iter-nit)/nthin) = y.n_rows*log(sigma2)/2.0 + pow(norm(y - mean_part), 2)/(2.0*sigma2);
		if(pos_missing.n_elem > 0){
			pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		}
	}
}

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(Rcpp::_["beta_draws"] = beta_store,
                          Rcpp::_["sigma2_draws"] = sigma2_store,
						  Rcpp::_["tau2_draws"] = tau2_store,
						  Rcpp::_["theta_draws"] = theta_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration);
}



// [[Rcpp::export]]
Rcpp::List VA_MSM_MCMC(arma::vec& y, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::vec& phi, arma::vec& theta, arma::vec& eig_value, arma::vec& D_vector_full_inv, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, int nit, int nmc, int nthin) {

int k_0 = V_mat.n_cols;
arma::mat tXX = X.t()*X;
arma::mat tX = X.t();
arma::mat V_D_inv = V_mat.each_col() % D_vector_full_inv;
arma::mat tV_D_inv = V_D_inv.t();
arma::vec X_beta = X * beta;
arma::vec V_theta = V_mat*theta;

arma::uvec pos_missing = findNaN(y);
arma::vec y_pred;

double sigma2_post_shape = sigma2_prior_shape + y.n_rows/2.0;
double tau2_post_shape = tau2_prior_shape + y.n_rows/2.0 + k_0/2.0;

arma::mat tV_D_inv_V = tV_D_inv*V_mat;
arma::mat theta_post_precision_chol = chol(tV_D_inv_V + arma::diagmat(eig_value), "lower");
arma::mat theta_post_precision_chol_inv = arma::inv(trimatl(theta_post_precision_chol)); 
arma::mat theta_post_dispersion = theta_post_precision_chol_inv.t()*theta_post_precision_chol_inv; 

arma::vec mean_part = X_beta + phi;
if(pos_missing.n_elem > 0){
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y.elem(pos_missing) = y_pred;
}

//during the mcmc, you need to store the simulated parameters, so define storage variables

Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericMatrix phi_store(nmc/nthin, phi.n_rows);
Rcpp::NumericMatrix theta_store(nmc/nthin, k_0);
Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);

// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of beta is Multivariate Normal
	
 	arma::vec y_beta = y - phi;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion *( tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta = (X * beta);

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 
	
	// posterior distribution of tau2 is Inverse Gamma
	
	arma::vec residual_phi = phi - V_theta;
	double sum_S2_phi = sum(residual_phi % residual_phi % D_vector_full_inv);
	double tau2_post_scale = 1.0/(tau2_prior_rate + sum_S2_phi/2.0 + sum(eig_value%theta%theta)/2.0);
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of phi is Normal
	
	arma::vec y_phi = residual + phi; 
	arma::vec phi_post_var = 1.0/( 1/sigma2 + (1/tau2) * D_vector_full_inv );    
	arma::vec phi_post_mean = phi_post_var%( (1.0/sigma2) * y_phi + (1.0/tau2) * (V_theta % D_vector_full_inv) );
 	phi = phi_post_mean + arma::sqrt(phi_post_var)%arma::randn(y.n_rows); 

	// posterior distribution of theta is Multivariate Normal
	
	arma::vec theta_post_mean_temp = tV_D_inv * phi;
	theta = theta_post_dispersion * (theta_post_mean_temp + theta_post_precision_chol*(sqrt(tau2)*arma::randn(k_0)) );
		
	V_theta =  V_mat*theta;

	// predict missing values of data
	
	mean_part = X_beta + phi;
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y.elem(pos_missing) = y_pred;
	}

	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		sigma2_store((iter-nit)/nthin) = sigma2;
		tau2_store((iter-nit)/nthin) = tau2;
		theta_store((iter-nit)/nthin,_) = NumericVector(theta.begin(), theta.end());
		phi_store((iter-nit)/nthin,_) = NumericVector(phi.begin(), phi.end());
		nlog_likelihood_store((iter-nit)/nthin) = y.n_rows*log(sigma2)/2.0 + pow(norm(y - mean_part), 2)/(2.0*sigma2);
		if(pos_missing.n_elem > 0){
			pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		}

	}
}

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(Rcpp::_["beta_draws"] = beta_store,
                          Rcpp::_["sigma2_draws"] = sigma2_store,
						  Rcpp::_["tau2_draws"] = tau2_store,
						  Rcpp::_["phi_draws"] = phi_store,
						  Rcpp::_["theta_draws"] = theta_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration);
}


// [[Rcpp::export]]
Rcpp::List VA_MSM_Marginalized_MCMC(arma::vec& y, arma::mat& X_V_mat, arma::vec& beta, double sigma2, double tau2, arma::vec& var_tau2_part, arma::vec& eig_value, arma::vec& D_vector_full, arma::vec& beta_prior_precision_diag, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, int k_0, double var_MH, int nit, int nmc, int nthin) {

//Environment base("package:base");        
//Function multiply = base["*"];           

//NumericMatrix X_L_mat_NumericMatrix = Rcpp::wrap(X_V_mat);
//NumericVector var_tau2_part_NumericVector = NumericVector(var_tau2_part.begin(), var_tau2_part.end());

arma::vec X_V_mat_beta = X_V_mat * beta;

arma::uvec pos_missing = findNaN(y);
arma::vec y_pred;

double sigma2_post_shape = sigma2_prior_shape + y.n_rows/2.0 + k_0/2.0;
double accept_tau2	= 0.0;

if(pos_missing.n_elem > 0){
	y_pred = X_V_mat_beta.elem(pos_missing) + arma::sqrt(sigma2*var_tau2_part.elem(pos_missing)) % arma::randn(pos_missing.n_elem);
	y.elem(pos_missing) = y_pred;
}

Rcpp::NumericMatrix beta_store(nmc/nthin, X_V_mat.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);

// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of joint beta and theta is Multivariate Normal
	
	//NumericMatrix X_L_mat_by_var_temp = multiply(X_L_mat_NumericMatrix, 1.0/var_tau2_part_NumericVector);
	//arma::mat X_L_mat_by_var = arma::mat (X_L_mat_by_var_temp.begin(), X_L_mat_by_var_temp.nrow(), X_L_mat_by_var_temp.ncol(), false);
	
	arma::mat X_V_mat_by_var = X_V_mat.each_col() / var_tau2_part;
	arma::mat tXX = X_V_mat_by_var.t() * X_V_mat;
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + arma::diagmat(arma::join_vert( beta_prior_precision_diag, (1.0/(sigma2*tau2)) * eig_value )) );
	arma::vec  beta_post_mean = (1.0/sigma2) * (beta_post_dispersion *( X_V_mat_by_var.t() * y));
	
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);
	arma::vec theta = beta.tail(k_0);
	
	X_V_mat_beta = X_V_mat * beta;

	// posterior distribution of sigma2 is Inverse Gamma

	arma::vec residual = y - X_V_mat_beta;
	double sum_S2_data = sum(residual % residual % (1.0/var_tau2_part));
	double sum_S2_theta = sum(theta % theta % eig_value);
	//double sum_S2_data = pow(norm(residual/arma::sqrt(var_tau2_part)), 2);
	//double sum_S2_theta = pow(norm(theta%arma::sqrt(eig_value)), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*sum_S2_data + 0.5*sum_S2_theta*(1.0/tau2));
    sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior samples of tau2 using MH algorithm
	
	double tau2_prop = R::rlnorm (log(tau2), var_MH);
	arma::vec var_tau2_part_prop = (1 + tau2_prop*D_vector_full);
	double sum_S2_data_prop = sum(residual % residual % (1.0/var_tau2_part_prop));
	
	double pa1 = 0.5*sum( log(var_tau2_part/var_tau2_part_prop) );
	double pa2 = (sum_S2_data - sum_S2_data_prop)/(2*sigma2);
	double pa3 = (tau2_prior_shape + 0.5*k_0)* (log(tau2) - log(tau2_prop)); 
	double pa4 = (1.0/tau2 - 1.0/tau2_prop)*(tau2_prior_rate + sum_S2_theta/(2*sigma2)) ;
	double pa = arma::min(arma::vec {0, pa1 + pa2 + pa3 + pa4});

	if (R::rexp(1) >  - pa)
		{
		tau2 = tau2_prop;
		var_tau2_part = var_tau2_part_prop;
		//var_tau2_part_NumericVector = NumericVector(var_tau2_part.begin(), var_tau2_part.end());
		accept_tau2 = accept_tau2 + 1;
		}

	if(pos_missing.n_elem > 0){
		y_pred = X_V_mat_beta.elem(pos_missing) + arma::sqrt(sigma2*var_tau2_part.elem(pos_missing)) % arma::randn(pos_missing.n_elem);
		y.elem(pos_missing) = y_pred;
	}
	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		sigma2_store((iter-nit)/nthin) = sigma2;
		tau2_store((iter-nit)/nthin) = tau2;
		nlog_likelihood_store((iter-nit)/nthin) = sum( arma::log(var_tau2_part) )/2.0 + y.n_rows*log(sigma2)/2.0 + pow(norm((y - X_V_mat_beta)/arma::sqrt(var_tau2_part)), 2)/(2.0*sigma2);
		if(pos_missing.n_elem > 0){
			pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		}
		}
}

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

    return Rcpp::List::create(Rcpp::_["beta_draws"] = beta_store,
                              Rcpp::_["sigma2_draws"] = sigma2_store,
							  Rcpp::_["tau2_draws"] = tau2_store,
							  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
							  Rcpp::_["pred_draws"] = pred_store,
							  Rcpp::_["acceptance_ratio_tau2"] = accept_tau2/(nit+nmc),
							  Rcpp::_["mcmc_duration_in_minutes"] = duration);
}

// [[Rcpp::export]]
Rcpp::List MSM_variable_k_MCMC(arma::vec& y, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::vec& theta, arma::vec& gamma, double prob, arma::vec& eig_value, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, int nit, int nmc, int nthin) {

int k_0 = V_mat.n_cols;
arma::mat tXX = X.t()*X;
arma::mat tX = X.t();
arma::mat tV_mat = V_mat.t();
arma::mat tXV = tX * V_mat;
arma::mat tVX = tXV.t();

arma::vec tXy, tVy;
arma::vec tXy_pos_avail, tVy_pos_avail, tXy_pos_missing, tVy_pos_missing;
arma::mat tX_pos_missing, tV_mat_pos_missing;
arma::uvec pos_avail;

arma::vec X_beta = X * beta; 
arma::vec V_theta = V_mat*theta; 

arma::uvec pos_missing = findNaN(y);
arma::vec y_pred;  

arma::vec theta_temp(k_0, arma::fill::zeros);

arma::vec mean_part = X_beta + V_theta;

if(pos_missing.n_elem > 0){
	
	arma::uvec all = arma::regspace<arma::uvec>(0, tX.n_cols - 1);

	pos_avail = all;
	pos_avail.shed_rows(pos_missing);

	tXy_pos_avail = tX.cols(pos_avail) * y.elem(pos_avail); 
	tVy_pos_avail = tV_mat.cols(pos_avail) * y.elem(pos_avail); 
	
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y.elem(pos_missing) = y_pred;
	
	tX_pos_missing = tX.cols(pos_missing);
	tV_mat_pos_missing = tV_mat.cols(pos_missing);
	
	tXy_pos_missing = tX_pos_missing * y_pred; 
	tVy_pos_missing = tV_mat_pos_missing * y_pred; 

	tXy = tXy_pos_avail + tXy_pos_missing; 
	tVy = tVy_pos_avail + tVy_pos_missing;
	
} else {
	tXy = tX * y; 
	tVy = tV_mat * y; 	
}

double SSR_theta = sum(eig_value%theta%theta);
double n_gamma = sum(gamma);

//during the mcmc, you need to store the simulated parameters, so define storage variables
Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericMatrix gamma_store(nmc/nthin, k_0);
Rcpp::NumericMatrix post_odd_store(nmc/nthin, k_0);
Rcpp::NumericMatrix theta_store(nmc/nthin, k_0);
Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);

// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of beta is Multivariate Normal
	
	arma::vec tXy_minus_tXVtheta = tXy - (tXV * theta);
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion * tXy_minus_tXVtheta;
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y - X_beta - V_theta;
	
	double SSR = pow(norm(residual), 2);
	double sigma2_post_shape = sigma2_prior_shape + y.n_rows/2.0 + n_gamma/2.0;
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR + 0.5*SSR_theta/tau2);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior distribution of tau2 is Inverse Gamma
	double tau2_post_shape = tau2_prior_shape + n_gamma/2.0;
	double tau2_post_scale = 1.0/(tau2_prior_rate + 0.5*SSR_theta/sigma2);
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of gamma is Bernoulli

	arma::vec tV_y_minus_Xbeta = tVy - (tVX * beta);
	arma::vec tV_y_minus_Xbeta_square = pow(tV_y_minus_Xbeta, 2);
	arma::vec temp = eig_value/(tau2 + eig_value);
	
	arma::vec gamma_likelihood_part = sqrt(temp) % exp((0.5/sigma2) * ((1.0 - temp) % tV_y_minus_Xbeta_square));
	
	arma::vec posterior_odd = (prob/ (1.0 - prob))*gamma_likelihood_part;

    // Generate uniform random numbers: runif(k_0)
    arma::vec u = arma::randu<arma::vec>(k_0);
    
    arma::vec gamma = arma::ceil( (1.0 - 1.0/(1.0 + posterior_odd)) - u );
	arma::uvec pos_gamma = arma::find(gamma == 1);
	n_gamma = sum(gamma);

	// posterior distribution of theta is Multivariate Normal
	
	if(n_gamma>0){
		
		arma::vec theta_post_var_temp = tau2/(tau2+eig_value);
		arma::vec theta_post_mean = theta_post_var_temp%tV_y_minus_Xbeta;
		theta = theta_temp;
		theta.elem(pos_gamma) = theta_post_mean.elem(pos_gamma) + arma::sqrt(sigma2*theta_post_var_temp.elem(pos_gamma))%arma::randn(n_gamma);
		
		} else {
		
		theta = theta_temp;
		
		}
		
	V_theta =  V_mat*theta;
		
	SSR_theta = sum(eig_value%theta%theta);

	// predict missing values of data
	
	mean_part = X_beta + V_theta;
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y.elem(pos_missing) = y_pred;
		
		tXy_pos_missing = tX_pos_missing * y_pred; 
		tVy_pos_missing = tV_mat_pos_missing * y_pred; 

		tXy = tXy_pos_avail + tXy_pos_missing; 
		tVy = tVy_pos_avail + tVy_pos_missing;
	}
		
	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		sigma2_store((iter-nit)/nthin) = sigma2;
		tau2_store((iter-nit)/nthin) = tau2;
		gamma_store((iter-nit)/nthin,_) = NumericVector(gamma.begin(), gamma.end());
		post_odd_store((iter-nit)/nthin,_) = NumericVector(posterior_odd.begin(), posterior_odd.end());
		theta_store((iter-nit)/nthin,_) = NumericVector(theta.begin(), theta.end());
		nlog_likelihood_store((iter-nit)/nthin) = y.n_rows*log(sigma2)/2.0 + pow(norm(y - mean_part), 2)/(2.0*sigma2);
		if(pos_missing.n_elem > 0){
			pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		}
	}
}

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(Rcpp::_["beta_draws"] = beta_store,
                          Rcpp::_["sigma2_draws"] = sigma2_store,
						  Rcpp::_["tau2_draws"] = tau2_store,
						  Rcpp::_["gamma_draws"] = gamma_store,
						  Rcpp::_["post_odd_draws"] = post_odd_store,
						  Rcpp::_["theta_draws"] = theta_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration);
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////// AR models ///////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////

extern "C" {
    void dpbtrf_(const char* UPLO, const int* N, const int* KD, double* AB, const int* LDAB, int* INFO);
    void dtbtrs_(const char* UPLO, const char* TRANS, const char* DIAG, const int* N, const int* KD, const int* NRHS, double* AB, const int* LDAB, double* B, const int* LDB, int* INFO);
}

// [[Rcpp::export]]
arma::vec AR1_part(arma::vec& mean_temp, arma::mat& prior_precision_matrix, arma::vec& var_fixed_part, double sigma2, double tau2) {

	arma::vec temp(1, 1, arma::fill::zeros);
	arma::mat band_precision_temp = join_rows(prior_precision_matrix.diag(), arma::join_vert(prior_precision_matrix.diag(-1), temp));
	
	arma::mat band_precision = (arma::kron((1/tau2)*var_fixed_part, band_precision_temp)).t();
	band_precision.row(0) += 1.0/sigma2;
	
    int N = band_precision.n_cols;
    int KD = 1; // Number of subdiagonals
    int LDAB = band_precision.n_rows; // Leading dimension of band_precision
    int NRHS = 1; // Number of right-hand sides
    int INFO = 0;

    // Step 1: Cholesky decomposition with dpbtrf
    dpbtrf_("L", &N, &KD, band_precision.memptr(), &LDAB, &INFO);
    //if (INFO != 0) Rcpp::stop("Cholesky decomposition failed with info = %d", INFO);

    // Step 2: Solve the system for mean_temp using dtbtrs
    dtbtrs_("L", "N", "N", &N, &KD, &NRHS, band_precision.memptr(), &LDAB, mean_temp.memptr(), &N, &INFO);
    //if (INFO != 0) Rcpp::stop("System solving failed with info = %d", INFO);

    // Step 3: Extensive check with multiple right-hand sides
    arma::mat Z(N, NRHS, arma::fill::randn); // Random matrix for extensive check
	Z += mean_temp;
    dtbtrs_("L", "T", "N", &N, &KD, &NRHS, band_precision.memptr(), &LDAB, Z.memptr(), &N, &INFO);

    return Z; // Return the solution matrix from the extensive check
}

// [[Rcpp::export]]
arma::mat create_AR1_precision_mat(double kappa2, double eta, int time) {
    // Initialize the first column for the Toeplitz matrix
    arma::vec first_col(time, 1, arma::fill::zeros);
    if (time > 1) { // Ensure there is more than one month to avoid accessing invalid index
        first_col(1) = -eta / kappa2;
    }
    
    // Create Toeplitz matrix
    arma::mat covmat = arma::toeplitz(first_col);
    arma::vec covmat_diag(time, 1, arma::fill::ones);
	covmat_diag.rows(1,time-2) *= (1 + eta * eta);
	covmat_diag *= 1/kappa2;
	
	covmat.diag() = covmat_diag;
	    
    return covmat;
}

// [[Rcpp::export]]
int randmult(const arma::vec& p) {
    // Generate a random number from U[0,1)
    double randomValue = arma::randu();

    // Compute the cumulative sum of p
    arma::vec cumsumP = arma::cumsum(p);

    // Find the first index where cumsumP exceeds randomValue
    for (unsigned int i = 0; i < cumsumP.n_elem; ++i) {
        if (cumsumP(i) > randomValue) {
            return i;
        }
    }
}

// [[Rcpp::export]]
Rcpp::List ARMSM_MCMC(arma::mat& y_TS, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::mat& psi_Tk0, double eta, arma::vec& eig_value, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, arma::vec& eta_grid, int nit, int nmc, int nthin) {

int k_0 = V_mat.n_cols;
int S = y_TS.n_cols;
int T = y_TS.n_rows;
arma::vec y_long = arma::vectorise(y_TS);
arma::mat tXX = X.t()*X;
arma::mat tX = X.t();
arma::mat tV_mat = V_mat.t();
arma::mat X_beta = X * beta; 
arma::mat V_psi = arma::vectorise(psi_Tk0.rows(1,T)*tV_mat);  

arma::uvec pos_missing = findNaN(y_long);
arma::vec y_pred;  

double sigma2_post_shape = sigma2_prior_shape + 0.5*S*T;
double tau2_post_shape = tau2_prior_shape + 0.5*(T+1)*k_0;

arma::mat mean_part = X_beta + V_psi;
if(pos_missing.n_elem > 0){
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y_long.elem(pos_missing) = y_pred;
}

//during the mcmc, you need to store the simulated parameters, so define storage variables
Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericVector eta_store(nmc/nthin);
Rcpp::NumericMatrix psi_store(nmc/nthin, (T+1)*k_0);
Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);

// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of beta is Multivariate Normal
	
 	arma::vec y_beta = y_long - V_psi;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion *( tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior distribution of tau2 is Inverse Gamma
	double tau2_post_scale = 1.0/(tau2_prior_rate + 0.5 * (1 - pow(eta, 2)) * arma::as_scalar(pow(psi_Tk0.row(0), 2)*eig_value) + 0.5*accu(pow(psi_Tk0.rows(1, T) - eta *  psi_Tk0.rows(0, T-1), 2)*eig_value));
	
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// simulate eta_theta via grid sampling

	double eta_psi_part1 = (0.5/tau2)*accu(pow(psi_Tk0.rows(1, T-1), 2)*eig_value);
				
	double eta_psi_part2 = (1.0/tau2)*accu( (psi_Tk0.rows(0, T-1)%psi_Tk0.rows(1, T))*eig_value);
	
	arma::vec log_prob_numerator_eta_vector = 0.5*k_0*arma::log(1 - pow(eta_grid, 2)) - (eta_psi_part1 * pow(eta_grid, 2) - eta_psi_part2 * eta_grid);
		
	arma::vec prob_numerator_eta_vector = arma::exp(log_prob_numerator_eta_vector - arma::max(log_prob_numerator_eta_vector));

	eta = eta_grid(randmult(prob_numerator_eta_vector/accu(prob_numerator_eta_vector)));

	// posterior distribution of psi is Multivariate Normal
	
	arma::vec y_psi = residual + V_psi; 
	arma::mat y_psi_mat = reshape(y_psi, T, S);
	arma::vec psi_post_mean_temp = (1.0/sigma2)*arma::vectorise(y_psi_mat*V_mat);
	
	arma::mat psi_prior_precision_matrix = create_AR1_precision_mat(1.0, eta, T);
	
	arma::vec psi_vector = AR1_part(psi_post_mean_temp, psi_prior_precision_matrix, eig_value, sigma2, tau2);
	
	
    psi_Tk0.rows(1, T) = reshape(psi_vector, T, k_0);

	// posterior distribution of psi_0 is Multivariate Normal	
	
	psi_Tk0.row(0) = eta*psi_Tk0.row(1) + (arma::sqrt(tau2/eig_value) % arma::randn(k_0)).t(); 

	V_psi = arma::vectorise(psi_Tk0.rows(1,T)*tV_mat);

	// predict missing values of data
	
	mean_part = X_beta + V_psi;
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y_long.elem(pos_missing) = y_pred;
	}

	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		sigma2_store((iter-nit)/nthin) = sigma2;
		tau2_store((iter-nit)/nthin) = tau2;
		eta_store((iter-nit)/nthin) = eta;
		arma::vec psi_vec = psi_Tk0.as_col();
		psi_store((iter-nit)/nthin,_) = NumericVector(psi_vec.begin(), psi_vec.end());
		nlog_likelihood_store((iter-nit)/nthin) = S*T*log(sigma2)/2.0 + accu(pow(y_long - mean_part, 2))/(2.0*sigma2);
		if(pos_missing.n_elem > 0){
			pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		}
	}

}	

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(Rcpp::_["beta_draws"] = beta_store,
                          Rcpp::_["sigma2_draws"] = sigma2_store,
						  Rcpp::_["tau2_draws"] = tau2_store,
						  Rcpp::_["eta_draws"] = eta_store,
						  Rcpp::_["psi_draws"] = psi_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration);

}

// [[Rcpp::export]]
Rcpp::List ARVA_MSM_MCMC(arma::mat& y_TS, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::mat& psi_Tk0, arma::mat& epsilon_dotdot_TS, double eta, arma::vec& eig_value, arma::vec& D_vector_full_inv, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, arma::vec& eta_grid, int nit, int nmc, int nthin) {

int k_0 = V_mat.n_cols;
int S = y_TS.n_cols;
int T = y_TS.n_rows;
arma::vec y_long = arma::vectorise(y_TS);
arma::vec epsilon_dotdot = arma::vectorise(epsilon_dotdot_TS.rows(1,T));
arma::mat tXX = X.t()*X;
arma::mat tX = X.t();
arma::mat tV_mat = V_mat.t();
arma::vec X_beta = X * beta; 
arma::vec V_psi = arma::vectorise(psi_Tk0.rows(1,T)*tV_mat); 

arma::uvec pos_missing = findNaN(y_long);
arma::vec y_pred;  

double sigma2_post_shape = sigma2_prior_shape + 0.5*T*S;
double tau2_post_shape = tau2_prior_shape + 0.5*(T+1)*k_0 + 0.5*(T+1)*S;

arma::vec mean_part = X_beta + V_psi + epsilon_dotdot;
if(pos_missing.n_elem > 0){
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y_long.elem(pos_missing) = y_pred;
}

//during the mcmc, you need to store the simulated parameters, so define storage variables
Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericVector eta_store(nmc/nthin);
Rcpp::NumericMatrix psi_store(nmc/nthin, (T+1)*k_0);
Rcpp::NumericMatrix epsilon_dotdot_sum_store((T+1), S);
Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);

// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {

	// posterior distribution of beta is Multivariate Normal
	
 	arma::vec y_beta = y_long - V_psi - epsilon_dotdot;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion * (tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior distribution of tau2 is Inverse Gamma
	
	double tau2_psi_part = 0.5*(1 - pow(eta, 2))*arma::as_scalar(pow(psi_Tk0.row(0), 2)*eig_value) + 0.5*accu(pow(psi_Tk0.rows(1, T) - eta *  psi_Tk0.rows(0, T-1), 2)*eig_value);
	
	double tau2_epsilon_dotdot_part = 0.5*(1 - pow(eta, 2))*arma::as_scalar(pow( epsilon_dotdot_TS.row(0), 2)*D_vector_full_inv) + 0.5*accu(pow(epsilon_dotdot_TS.rows(1, T) - eta*epsilon_dotdot_TS.rows(0, T-1), 2)*D_vector_full_inv);
	
	double tau2_post_scale = 1.0/(tau2_prior_rate + tau2_psi_part + tau2_epsilon_dotdot_part);
	
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// simulate eta_theta via grid sampling

	double eta_psi_part1 = (0.5/tau2)*accu(pow(psi_Tk0.rows(1, T-1), 2)*eig_value);		
	double eta_psi_part2 = (1.0/tau2)*accu( (psi_Tk0.rows(0, T-1)%psi_Tk0.rows(1, T))*eig_value);
	
	double eta_epsilon_dotdot_part1 = (0.5/tau2)*accu( pow(epsilon_dotdot_TS.rows(1, T-1), 2)*D_vector_full_inv);			
	double eta_epsilon_dotdot_part2 = (1.0/tau2)*accu( (epsilon_dotdot_TS.rows(0, T-1)%epsilon_dotdot_TS.rows(1, T))*D_vector_full_inv);
	
	arma::vec log_prob_numerator_eta_vector = 0.5*(S+k_0)*arma::log(1 - pow(eta_grid, 2)) - ( (eta_psi_part1 + eta_epsilon_dotdot_part1) * pow(eta_grid, 2) - (eta_psi_part2 + eta_epsilon_dotdot_part2) * eta_grid);
	
	arma::vec prob_numerator_eta_vector = arma::exp(log_prob_numerator_eta_vector - arma::max(log_prob_numerator_eta_vector));

	eta = eta_grid(randmult(prob_numerator_eta_vector/accu(prob_numerator_eta_vector)));

	// posterior distribution of psi is Multivariate Normal
	
	arma::vec y_psi = residual + V_psi;
	arma::mat y_psi_mat = reshape(y_psi, T, S);
	arma::vec psi_post_mean_temp = (1.0/sigma2)*arma::vectorise(y_psi_mat*V_mat);
	
	arma::mat psi_prior_precision_matrix = create_AR1_precision_mat(1.0, eta, T);
	
	arma::vec psi_vector = AR1_part(psi_post_mean_temp, psi_prior_precision_matrix, eig_value, sigma2, tau2);
	
	psi_Tk0.rows(1, T) = reshape(psi_vector, T, k_0);

	// posterior distribution of psi_0 is Multivariate Normal	
	
	psi_Tk0.row(0) = eta*psi_Tk0.row(1) + (arma::sqrt(tau2/eig_value) % arma::randn(k_0)).t(); 

	V_psi = arma::vectorise(psi_Tk0.rows(1,T)*tV_mat);

	// posterior distribution of epsilon_dotdot is Multivariate Normal
	
	arma::vec y_epsilon_dotdot = (1.0/sigma2)*(y_psi + epsilon_dotdot - V_psi);
	
	epsilon_dotdot = AR1_part(y_epsilon_dotdot, psi_prior_precision_matrix, D_vector_full_inv, sigma2, tau2);

	epsilon_dotdot_TS.rows(1, T) = reshape(epsilon_dotdot, T, S);

	// posterior distribution of delta_0 is Multivariate Normal

	epsilon_dotdot_TS.row(0) = eta*epsilon_dotdot_TS.row(1) + (arma::sqrt(tau2/D_vector_full_inv) % arma::randn(S)).t();
	
	// predict missing values of data
	
	mean_part = X_beta + V_psi + epsilon_dotdot;
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y_long.elem(pos_missing) = y_pred;
	}

	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		sigma2_store((iter-nit)/nthin) = sigma2;
		tau2_store((iter-nit)/nthin) = tau2;
		eta_store((iter-nit)/nthin) = eta;
		arma::vec psi_vec = psi_Tk0.as_col();
		psi_store((iter-nit)/nthin,_) = NumericVector(psi_vec.begin(), psi_vec.end());
		NumericMatrix epsilon_dotdot_TS_temp = Rcpp::wrap(epsilon_dotdot_TS);
		epsilon_dotdot_sum_store += epsilon_dotdot_TS_temp;
		nlog_likelihood_store((iter-nit)/nthin) = 0.5*S*T*log(sigma2) + accu(pow(y_long - mean_part, 2))/(2.0*sigma2);
		if(pos_missing.n_elem > 0){
			pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		}
	}

}
// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(Rcpp::_["beta_draws"] = beta_store,
                          Rcpp::_["sigma2_draws"] = sigma2_store,
						  Rcpp::_["tau2_draws"] = tau2_store,
						  Rcpp::_["eta_draws"] = eta_store,
						  Rcpp::_["psi_draws"] = psi_store,
						  Rcpp::_["epsilon_dotdot_sum_draws"] = epsilon_dotdot_sum_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration);


}


// [[Rcpp::export]]
Rcpp::List indepdent_MSM_plus_AR1_timeseries_MCMC(arma::mat& y_TS, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::mat& psi_Tk0, arma::vec& eig_value, arma::vec& alpha, double alpha0, double eta_alpha, double kappa2, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, double kappa2_prior_shape, double kappa2_prior_rate, double eta_alpha_prior_var, int nit, int nmc, int nthin) {

// Access the R function
Environment global = Environment::global_env();
Function rtrunc_norm = global["rtrunc_norm"];

int k_0 = V_mat.n_cols;
int S = y_TS.n_cols;
int T = y_TS.n_rows;
arma::vec y_long = arma::vectorise(y_TS);
arma::mat tXX = X.t()*X;
arma::mat tX = X.t();
arma::mat tV_mat = V_mat.t();
arma::mat X_beta = X * beta; 
arma::mat V_psi = arma::vectorise(psi_Tk0*tV_mat);
arma::vec oneVecS(S, arma::fill::ones);  
arma::vec alpha_long = arma::kron(oneVecS, alpha);
arma::vec oneVecT(T, arma::fill::ones);  
arma::vec eig_value_long = arma::kron(eig_value, oneVecT);

arma::uvec pos_missing = findNaN(y_long);
arma::vec y_pred;  

double sigma2_post_shape = sigma2_prior_shape + 0.5*S*T;
double tau2_post_shape = tau2_prior_shape + 0.5*T*k_0;
double kappa2_post_shape = kappa2_prior_shape + 0.5*(T+1);
	
arma::mat mean_part = X_beta + V_psi;
if(pos_missing.n_elem > 0){
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y_long.elem(pos_missing) = y_pred;
}

//during the mcmc, you need to store the simulated parameters, so define storage variables
Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericMatrix psi_store(nmc/nthin, T*k_0);
Rcpp::NumericMatrix alpha_store(nmc/nthin, T);
Rcpp::NumericVector alpha0_store(nmc/nthin);
Rcpp::NumericVector eta_alpha_store(nmc/nthin);
Rcpp::NumericVector kappa2_store(nmc/nthin);
Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);


// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of beta is Multivariate Normal
	
 	arma::vec y_beta = y_long - V_psi - alpha_long;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion *( tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior distribution of tau2 is Inverse Gamma
	double tau2_post_scale = 1.0/(tau2_prior_rate + 0.5*accu(pow(psi_Tk0, 2)*eig_value));
	
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of psi is Multivariate Normal

	arma::vec y_psi = residual + V_psi; 
	arma::mat y_psi_mat = reshape(y_psi, T, S);
	
	arma::vec psi_post_var = 1.0/((1.0/sigma2) + (1.0/tau2)*eig_value_long);
	arma::vec psi_post_mean = (1.0/sigma2)*(psi_post_var % arma::vectorise(y_psi_mat*V_mat));
	
	arma::vec psi_vector = psi_post_mean + arma::sqrt(psi_post_var)%arma::randn(T*k_0);
	
    psi_Tk0 = reshape(psi_vector, T, k_0);

	V_psi = arma::vectorise(psi_Tk0*tV_mat);

	// simulate sample of alpha0 whose posterior distribution  is normal

	double alpha0 = eta_alpha* alpha(0) + sqrt(kappa2) * arma::randn<arma::vec>(1)[0];

	arma::vec alpha_temp = arma::join_vert(arma::vec(1).fill(alpha0), alpha.rows(0, T-2));
	
	// posterior distribution of kappa2 given others is Inverse Gamma

	double kappa2_post_scale = 1.0/(kappa2_prior_rate + 0.5*(1.0 - pow(eta_alpha, 2))*pow(alpha0, 2) + 0.5*accu(pow(alpha - eta_alpha*alpha_temp, 2)) );
	
	kappa2 = 1.0 / R::rgamma(kappa2_post_shape, kappa2_post_scale);

	// posterior distribution of eta_alpha given others is Truncated Normal
	
	double lim_eta_alpha = sqrt(1.0 - pow( sqrt(1-pow(eta_alpha, 2))*arma::randu<arma::vec>(1)[0] ,2));
	
	double eta_alpha_post_var = 1.0/ (accu(pow(alpha.rows(0, T-2), 2))/kappa2 + 1.0/eta_alpha_prior_var);
	double eta_alpha_mean = eta_alpha_post_var * arma::as_scalar(alpha.t()*alpha_temp)/ kappa2;

	NumericVector eta_alpha_temp = rtrunc_norm(1, -lim_eta_alpha, lim_eta_alpha, eta_alpha_mean, eta_alpha_post_var);
	eta_alpha = eta_alpha_temp(0);
	
	// posterior distribution of alpha given others is Normal

	arma::mat alpha_prior_precision_matrix = create_AR1_precision_mat(kappa2, eta_alpha, T);
	alpha_prior_precision_matrix.diag() += (S/sigma2)*oneVecT;
	arma::mat alpha_post_dispersion = inv_sympd( alpha_prior_precision_matrix);
	arma::vec y_alpha = y_psi - V_psi + alpha_long;
	arma::mat y_alpha_mat = reshape(y_alpha, T, S);
	arma::vec alpha_mean_temp = mean(y_alpha_mat, 1);
	
	arma::vec alpha_post_mean = alpha_post_dispersion * ((S/sigma2)*alpha_mean_temp);

	alpha = mvrnorm_chol(alpha_post_mean, alpha_post_dispersion);

	arma::vec alpha_long = arma::kron(oneVecS, alpha);

	// predict missing values of data
	
	mean_part = X_beta + V_psi + alpha_long;
	
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y_long.elem(pos_missing) = y_pred;
	}

	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		sigma2_store((iter-nit)/nthin) = sigma2;
		tau2_store((iter-nit)/nthin) = tau2;
		arma::vec psi_vec = psi_Tk0.as_col();
		psi_store((iter-nit)/nthin,_) = NumericVector(psi_vec.begin(), psi_vec.end());
		alpha_store((iter-nit)/nthin,_) = NumericVector(alpha.begin(), alpha.end());
		alpha0_store((iter-nit)/nthin) = alpha0;
		eta_alpha_store((iter-nit)/nthin) = eta_alpha;
		kappa2_store((iter-nit)/nthin) = kappa2;
		nlog_likelihood_store((iter-nit)/nthin) = S*T*log(sigma2)/2.0 + accu(pow(y_long - mean_part, 2))/(2.0*sigma2);
		if(pos_missing.n_elem > 0){
			pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		}
	}

}	

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(Rcpp::_["beta_draws"] = beta_store,
                          Rcpp::_["sigma2_draws"] = sigma2_store,
						  Rcpp::_["tau2_draws"] = tau2_store,
						  Rcpp::_["psi_draws"] = psi_store,
						  Rcpp::_["alpha_draws"] = alpha_store,
						  Rcpp::_["alpha0_draws"] = alpha0_store,
						  Rcpp::_["eta_alpha_draws"] = eta_alpha_store,
						  Rcpp::_["kappa2_draws"] = kappa2_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration
						  );

}


// [[Rcpp::export]]
NumericVector spatailsmoothness(NumericMatrix W_ids, NumericVector n_neighbours_extended, const int n_W_ids, NumericMatrix X, const int n_col_X)
{
// W_ids is a matrix of size (n_W_ids X 2) where each row contains the pair of the neighborhood cell numbers
// n_neighbours_extended is a vector of length n_W_ids that contains the number of neighbors of the cell in the first column of W_ids
// X is the matrix and we want to compute the spatail smoothness of each column of X
// n_col_X is the number of columns in X
// Compute spatial smoothness of a data
// total_variablity = sum_{i,j} w_{ij} (y_i - y_j)^2/w_{i+} 
// spatail_smoothness = 1/total_variablity
// Create new objects 
NumericVector spatail_smoothness(n_col_X);
   
for(int iter = 0; iter < n_col_X; iter++)
{

double total_variablity = 0;
   
// Compute the total spatail variability
    for(int l = 0; l < n_W_ids; l++)
    {
    total_variablity += pow(X((W_ids(l,0) - 1), iter) - X((W_ids(l,1) - 1), iter), 2.0)/n_neighbours_extended[l];     
	}		
           
// Compute the spatail smoothness
spatail_smoothness[iter] = 1/total_variablity;
}

// Return the spatail smoothness
return spatail_smoothness;
}
