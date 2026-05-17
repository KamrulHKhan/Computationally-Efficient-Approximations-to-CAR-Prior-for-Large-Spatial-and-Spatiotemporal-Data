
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
double trunc_rnorm(double a, double b, double mu, double sigma2) {
  
  //pnorm(a, mu, sqrt(sigma2), 1, 0) here mu is the mean, sqrt(sigma2) is the sd, 1 means lower.tail = TRUE, 0 means log.p = FALSE
  
  double F_a = R::pnorm(a, mu, sqrt(sigma2), 1, 0);
  double F_b = R::pnorm(b, mu, sqrt(sigma2), 1, 0);
  double u = F_a + (F_b - F_a)*R::runif(0.0, 1.0);
  double result = R::qnorm(u, mu, sqrt(sigma2), 1, 0);
  
  return result;
}

//////////////////////////////////////////////////////////////////////////////////
//////////////////////////////// AR models ///////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////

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
Rcpp::List indepdent_MSM_plus_AR1_timeseries_MCMC(arma::mat& y_TS, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::mat& psi_Tk0, arma::vec& eig_value, arma::vec& alpha, double alpha0, double eta_alpha, double kappa2, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, double kappa2_prior_shape, double kappa2_prior_rate, double eta_alpha_prior_var, int nit, int nmc, int nthin) {

int k_0 = V_mat.n_cols;
int S = y_TS.n_cols;
int T = y_TS.n_rows;
arma::vec y_long = arma::vectorise(y_TS);
arma::mat tX = X.t();
arma::mat tXX = tX*X;
arma::mat tV_mat = V_mat.t();
arma::mat X_beta_long = X * beta; 
arma::mat V_psi_long = arma::vectorise(psi_Tk0*tV_mat);
arma::vec oneVecS(S, arma::fill::ones);  
arma::vec alpha_long = arma::kron(oneVecS, alpha);
arma::vec oneVecT(T, arma::fill::ones);  
arma::vec eig_value_long = arma::kron(eig_value, oneVecT);

arma::uvec pos_missing = findNaN(y_long);
arma::vec y_pred;  

double sigma2_post_shape = sigma2_prior_shape + 0.5*S*T;
double tau2_post_shape = tau2_prior_shape + 0.5*T*k_0;
double kappa2_post_shape = kappa2_prior_shape + 0.5*(T+1);
	
arma::mat mean_part = X_beta_long + V_psi_long + alpha_long;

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
	
 	arma::vec y_beta = y_long - V_psi_long - alpha_long;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion *( tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta_long = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta_long;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior distribution of tau2 is Inverse Gamma
	double tau2_post_scale = 1.0/(tau2_prior_rate + 0.5*accu(pow(psi_Tk0, 2)*eig_value));
	
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of psi is Multivariate Normal

	arma::vec y_psi = residual + V_psi_long; 
	arma::mat y_psi_mat = reshape(y_psi, T, S);
	
	arma::vec psi_post_var = 1.0/((1.0/sigma2) + (1.0/tau2)*eig_value_long);
	arma::vec psi_post_mean = (1.0/sigma2)*(psi_post_var % arma::vectorise(y_psi_mat*V_mat));
	
	arma::vec psi_vector = psi_post_mean + arma::sqrt(psi_post_var)%arma::randn(T*k_0);
	
    psi_Tk0 = reshape(psi_vector, T, k_0);

	V_psi_long = arma::vectorise(psi_Tk0*tV_mat);

	// simulate sample of alpha0 whose posterior distribution  is normal

	alpha0 = eta_alpha* alpha(0) + sqrt(kappa2) * arma::randn<arma::vec>(1)[0];

	arma::vec alpha_temp = arma::join_vert(arma::vec(1).fill(alpha0), alpha.rows(0, T-2));
	
	// posterior distribution of kappa2 given others is Inverse Gamma

	double kappa2_post_scale = 1.0/(kappa2_prior_rate + 0.5*(1.0 - pow(eta_alpha, 2))*pow(alpha0, 2) + 0.5*accu(pow(alpha - eta_alpha*alpha_temp, 2)) );
	
	kappa2 = 1.0 / R::rgamma(kappa2_post_shape, kappa2_post_scale);

	// posterior distribution of eta_alpha given others is Truncated Normal
	
	double lim_eta_alpha = sqrt(1.0 - pow( sqrt(1-pow(eta_alpha, 2))*arma::randu<arma::vec>(1)[0] ,2));
	
	double eta_alpha_post_var = 1.0/ (accu(pow(alpha.rows(0, T-2), 2))/kappa2 + 1.0/eta_alpha_prior_var);
	double eta_alpha_post_mean = eta_alpha_post_var * arma::as_scalar(alpha.t()*alpha_temp)/ kappa2;

	eta_alpha = trunc_rnorm(-lim_eta_alpha, lim_eta_alpha, eta_alpha_post_mean, eta_alpha_post_var);
	
	// posterior distribution of alpha given others is Normal

	arma::mat alpha_prior_precision_matrix = create_AR1_precision_mat(kappa2, eta_alpha, T);
	
	alpha_prior_precision_matrix.diag() += (S/sigma2)*oneVecT;
	
	arma::mat alpha_post_dispersion = inv_sympd( alpha_prior_precision_matrix);
	
	arma::vec y_alpha = y_psi - V_psi_long + alpha_long;
	arma::mat y_alpha_mat = reshape(y_alpha, T, S);
	arma::vec alpha_mean_temp = mean(y_alpha_mat, 1);
	
	arma::vec alpha_post_mean = alpha_post_dispersion * ((S/sigma2)*alpha_mean_temp);

	alpha = mvrnorm_chol(alpha_post_mean, alpha_post_dispersion);

	alpha_long = arma::kron(oneVecS, alpha);

	// predict missing values of data
	
	mean_part = X_beta_long + V_psi_long + alpha_long;
	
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
Rcpp::List indepdent_VA_MSM_plus_AR1_timeseries_MCMC(arma::mat& y_TS, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::mat& psi_Tk0, arma::mat& epsilon_dotdot_TS, arma::vec& eig_value, arma::vec& D_vector_full_inv, arma::vec& alpha, double alpha0, double eta_alpha, double kappa2, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, double kappa2_prior_shape, double kappa2_prior_rate, double eta_alpha_prior_var, int nit, int nmc, int nthin) {

// Access the R function
//Environment global = Environment::global_env();
//Function rtrunc_norm = global["rtrunc_norm"];

int k_0 = V_mat.n_cols;
int S = y_TS.n_cols;
int T = y_TS.n_rows;
arma::vec y_long = arma::vectorise(y_TS);
arma::vec epsilon_dotdot_long = arma::vectorise(epsilon_dotdot_TS);
arma::mat tX = X.t();
arma::mat tXX = tX*X;
arma::mat tV_mat = V_mat.t();
arma::mat X_beta_long = X * beta; 
arma::mat V_psi_long = arma::vectorise(psi_Tk0*tV_mat);
arma::vec oneVecS(S, arma::fill::ones);  
arma::vec alpha_long = arma::kron(oneVecS, alpha);
arma::vec oneVecT(T, arma::fill::ones);  
arma::vec eig_value_long = arma::kron(eig_value, oneVecT);
arma::vec D_vector_full_inv_long = arma::kron(D_vector_full_inv, oneVecT);
arma::uvec pos_missing = findNaN(y_long);
arma::vec y_pred;  

double sigma2_post_shape = sigma2_prior_shape + 0.5*S*T;
double tau2_post_shape = tau2_prior_shape + 0.5*S*T + 0.5*T*k_0;
double kappa2_post_shape = kappa2_prior_shape + 0.5*(T+1);
	
arma::mat mean_part = X_beta_long + V_psi_long + epsilon_dotdot_long + alpha_long;

if(pos_missing.n_elem > 0){
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y_long.elem(pos_missing) = y_pred;
}

//during the mcmc, you need to store the simulated parameters, so define storage variables
Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
Rcpp::NumericVector sigma2_store(nmc/nthin);
Rcpp::NumericVector tau2_store(nmc/nthin);
Rcpp::NumericMatrix psi_store(nmc/nthin, T*k_0);
Rcpp::NumericMatrix epsilon_dotdot_TS_sum_store(T, S);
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
	
 	arma::vec y_beta = y_long - V_psi_long - epsilon_dotdot_long - alpha_long;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion *( tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta_long = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta_long;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior distribution of tau2 is Inverse Gamma
	double tau2_post_scale = 1.0/(tau2_prior_rate + 0.5*accu(pow(psi_Tk0, 2)*eig_value) + 0.5*accu(pow(epsilon_dotdot_TS, 2)*D_vector_full_inv));
	
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of psi is Multivariate Normal

	arma::vec y_psi = residual + V_psi_long; 
	arma::mat y_psi_mat = reshape(y_psi, T, S);
	
	arma::vec psi_post_var = 1.0/((1.0/sigma2) + (1.0/tau2)*eig_value_long);
	arma::vec psi_post_mean = (1.0/sigma2)*(psi_post_var % arma::vectorise(y_psi_mat*V_mat));
	
	arma::vec psi_vector = psi_post_mean + arma::sqrt(psi_post_var)%arma::randn(T*k_0);
	
    psi_Tk0 = reshape(psi_vector, T, k_0);

	V_psi_long = arma::vectorise(psi_Tk0*tV_mat);

	// posterior distribution of epsilon_dotdot_long is Multivariate Normal

	arma::vec y_epsilon_dotdot;
	arma::vec epsilon_dotdot_post_mean;
	y_epsilon_dotdot = epsilon_dotdot_post_mean = (y_psi + epsilon_dotdot_long - V_psi_long);
	arma::vec epsilon_dotdot_post_var = 1.0/((1.0/sigma2) + (1.0/tau2)*D_vector_full_inv_long);
	
	epsilon_dotdot_post_mean %= (1.0/sigma2)*epsilon_dotdot_post_var;
	
	epsilon_dotdot_long = epsilon_dotdot_post_mean + arma::sqrt(epsilon_dotdot_post_var)%arma::randn(T*S);

	epsilon_dotdot_TS = reshape(epsilon_dotdot_long, T, S);

	// simulate sample of alpha0 whose posterior distribution  is normal

	alpha0 = eta_alpha* alpha(0) + sqrt(kappa2) * arma::randn<arma::vec>(1)[0];

	arma::vec alpha_temp = arma::join_vert(arma::vec(1).fill(alpha0), alpha.rows(0, T-2));
	
	// posterior distribution of kappa2 given others is Inverse Gamma

	double kappa2_post_scale = 1.0/(kappa2_prior_rate + 0.5*(1.0 - pow(eta_alpha, 2))*pow(alpha0, 2) + 0.5*accu(pow(alpha - eta_alpha*alpha_temp, 2)) );
	
	kappa2 = 1.0 / R::rgamma(kappa2_post_shape, kappa2_post_scale);

	// posterior distribution of eta_alpha given others is Truncated Normal
	
	double lim_eta_alpha = sqrt(1.0 - pow( sqrt(1-pow(eta_alpha, 2))*arma::randu<arma::vec>(1)[0] ,2));
	
	double eta_alpha_post_var = 1.0/ (accu(pow(alpha.rows(0, T-2), 2))/kappa2 + 1.0/eta_alpha_prior_var);
	double eta_alpha_post_mean = eta_alpha_post_var * arma::as_scalar(alpha.t()*alpha_temp)/ kappa2;

	eta_alpha = trunc_rnorm(-lim_eta_alpha, lim_eta_alpha, eta_alpha_post_mean, eta_alpha_post_var);
	
	// posterior distribution of alpha given others is Normal

	arma::mat alpha_prior_precision_matrix = create_AR1_precision_mat(kappa2, eta_alpha, T);
	alpha_prior_precision_matrix.diag() += (S/sigma2)*oneVecT;
	arma::mat alpha_post_dispersion = inv_sympd( alpha_prior_precision_matrix);
	
	arma::vec y_alpha = y_epsilon_dotdot - epsilon_dotdot_long + alpha_long;
	
	arma::mat y_alpha_mat = reshape(y_alpha, T, S);
	arma::vec alpha_mean_temp = mean(y_alpha_mat, 1);
	
	arma::vec alpha_post_mean = alpha_post_dispersion * ((S/sigma2)*alpha_mean_temp);

	alpha = mvrnorm_chol(alpha_post_mean, alpha_post_dispersion);

	alpha_long = arma::kron(oneVecS, alpha);

	// predict missing values of data
	
	mean_part = X_beta_long + V_psi_long + epsilon_dotdot_long + alpha_long;
	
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
		NumericMatrix epsilon_dotdot_TS_temp = Rcpp::wrap(epsilon_dotdot_TS);
		epsilon_dotdot_TS_sum_store += epsilon_dotdot_TS_temp;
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
						  Rcpp::_["epsilon_dotdot_sum_draws"] = epsilon_dotdot_TS_sum_store,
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
Rcpp::List indepdent_MSM_plus_AR1_timeseries_MCMC_cv(arma::mat& y_TS, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::mat& psi_Tk0, arma::vec& eig_value, arma::vec& alpha, double alpha0, double eta_alpha, double kappa2, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, double kappa2_prior_shape, double kappa2_prior_rate, double eta_alpha_prior_var, int nit, int nmc, int nthin, const arma::uvec& test_pos_TS) {

int k_0 = V_mat.n_cols;
int S = y_TS.n_cols;
int T = y_TS.n_rows;
arma::vec y_long = arma::vectorise(y_TS);
arma::mat tX = X.t();
arma::mat tXX = tX*X;
arma::mat tV_mat = V_mat.t();
arma::mat X_beta_long = X * beta; 
arma::mat V_psi_long = arma::vectorise(psi_Tk0*tV_mat);
arma::vec oneVecS(S, arma::fill::ones);  
arma::vec alpha_long = arma::kron(oneVecS, alpha);
arma::vec oneVecT(T, arma::fill::ones);  
arma::vec eig_value_long = arma::kron(eig_value, oneVecT);
arma::uvec test_pos = test_pos_TS - 1;

arma::uvec pos_missing = findNaN(y_long);
arma::vec y_pred;  

double sigma2_post_shape = sigma2_prior_shape + 0.5*S*T;
double tau2_post_shape = tau2_prior_shape + 0.5*T*k_0;
double kappa2_post_shape = kappa2_prior_shape + 0.5*(T+1);
	
arma::mat mean_part = X_beta_long + V_psi_long + alpha_long;

if(pos_missing.n_elem > 0){
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y_long.elem(pos_missing) = y_pred;
}

//during the mcmc, you need to store the simulated parameters, so define storage variables
//Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
//Rcpp::NumericVector sigma2_store(nmc/nthin);
//Rcpp::NumericVector tau2_store(nmc/nthin);
//Rcpp::NumericMatrix psi_store(nmc/nthin, T*k_0);
//Rcpp::NumericMatrix alpha_store(nmc/nthin, T);
//Rcpp::NumericVector alpha0_store(nmc/nthin);
//Rcpp::NumericVector eta_alpha_store(nmc/nthin);
//Rcpp::NumericVector kappa2_store(nmc/nthin);
//Rcpp::NumericMatrix pred_store(nmc/nthin, pos_missing.n_elem);
Rcpp::NumericMatrix pred_store(nmc/nthin, test_pos.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);


// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of beta is Multivariate Normal
	
 	arma::vec y_beta = y_long - V_psi_long - alpha_long;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion *( tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta_long = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta_long;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior distribution of tau2 is Inverse Gamma
	double tau2_post_scale = 1.0/(tau2_prior_rate + 0.5*accu(pow(psi_Tk0, 2)*eig_value));
	
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of psi is Multivariate Normal

	arma::vec y_psi = residual + V_psi_long; 
	arma::mat y_psi_mat = reshape(y_psi, T, S);
	
	arma::vec psi_post_var = 1.0/((1.0/sigma2) + (1.0/tau2)*eig_value_long);
	arma::vec psi_post_mean = (1.0/sigma2)*(psi_post_var % arma::vectorise(y_psi_mat*V_mat));
	
	arma::vec psi_vector = psi_post_mean + arma::sqrt(psi_post_var)%arma::randn(T*k_0);
	
    psi_Tk0 = reshape(psi_vector, T, k_0);

	V_psi_long = arma::vectorise(psi_Tk0*tV_mat);

	// simulate sample of alpha0 whose posterior distribution  is normal

	double alpha0 = eta_alpha* alpha(0) + sqrt(kappa2) * arma::randn<arma::vec>(1)[0];

	arma::vec alpha_temp = arma::join_vert(arma::vec(1).fill(alpha0), alpha.rows(0, T-2));
	
	// posterior distribution of kappa2 given others is Inverse Gamma

	double kappa2_post_scale = 1.0/(kappa2_prior_rate + 0.5*(1.0 - pow(eta_alpha, 2))*pow(alpha0, 2) + 0.5*accu(pow(alpha - eta_alpha*alpha_temp, 2)) );
	
	kappa2 = 1.0 / R::rgamma(kappa2_post_shape, kappa2_post_scale);

	// posterior distribution of eta_alpha given others is Truncated Normal
	
	double lim_eta_alpha = sqrt(1.0 - pow( sqrt(1-pow(eta_alpha, 2))*arma::randu<arma::vec>(1)[0] ,2));
	
	double eta_alpha_post_var = 1.0/ (accu(pow(alpha.rows(0, T-2), 2))/kappa2 + 1.0/eta_alpha_prior_var);
	double eta_alpha_post_mean = eta_alpha_post_var * arma::as_scalar(alpha.t()*alpha_temp)/ kappa2;

	eta_alpha = trunc_rnorm(-lim_eta_alpha, lim_eta_alpha, eta_alpha_post_mean, eta_alpha_post_var);
	
	// posterior distribution of alpha given others is Normal

	arma::mat alpha_prior_precision_matrix = create_AR1_precision_mat(kappa2, eta_alpha, T);
	
	alpha_prior_precision_matrix.diag() += (S/sigma2)*oneVecT;
	
	arma::mat alpha_post_dispersion = inv_sympd( alpha_prior_precision_matrix);
	
	arma::vec y_alpha = y_psi - V_psi_long + alpha_long;
	arma::mat y_alpha_mat = reshape(y_alpha, T, S);
	arma::vec alpha_mean_temp = mean(y_alpha_mat, 1);
	
	arma::vec alpha_post_mean = alpha_post_dispersion * ((S/sigma2)*alpha_mean_temp);

	alpha = mvrnorm_chol(alpha_post_mean, alpha_post_dispersion);

	alpha_long = arma::kron(oneVecS, alpha);

	// predict missing values of data
	
	mean_part = X_beta_long + V_psi_long + alpha_long;
	
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y_long.elem(pos_missing) = y_pred;
	}

	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		//beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		//sigma2_store((iter-nit)/nthin) = sigma2;
		//tau2_store((iter-nit)/nthin) = tau2;
		//arma::vec psi_vec = psi_Tk0.as_col();
		//psi_store((iter-nit)/nthin,_) = NumericVector(psi_vec.begin(), psi_vec.end());
		//alpha_store((iter-nit)/nthin,_) = NumericVector(alpha.begin(), alpha.end());
		//alpha0_store((iter-nit)/nthin) = alpha0;
		//eta_alpha_store((iter-nit)/nthin) = eta_alpha;
		//kappa2_store((iter-nit)/nthin) = kappa2;
		nlog_likelihood_store((iter-nit)/nthin) = S*T*log(sigma2)/2.0 + accu(pow(y_long - mean_part, 2))/(2.0*sigma2);
		arma::vec test_pred = y_long.elem(test_pos);
		pred_store((iter-nit)/nthin,_) =  NumericVector(test_pred.begin(), test_pred.end());
		//if(pos_missing.n_elem > 0){
		//	pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		//}
	}

}	

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(//Rcpp::_["beta_draws"] = beta_store,
                          //Rcpp::_["sigma2_draws"] = sigma2_store,
						  //Rcpp::_["tau2_draws"] = tau2_store,
						  //Rcpp::_["psi_draws"] = psi_store,
						  //Rcpp::_["alpha_draws"] = alpha_store,
						  //Rcpp::_["alpha0_draws"] = alpha0_store,
						  //Rcpp::_["eta_alpha_draws"] = eta_alpha_store,
						  //Rcpp::_["kappa2_draws"] = kappa2_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration
						  );

}



// [[Rcpp::export]]
Rcpp::List indepdent_VA_MSM_plus_AR1_timeseries_MCMC_cv(arma::mat& y_TS, arma::mat& X, arma::mat& V_mat, arma::vec& beta, double sigma2, double tau2, arma::mat& psi_Tk0, arma::mat& epsilon_dotdot_TS, arma::vec& eig_value, arma::vec& D_vector_full_inv, arma::vec& alpha, double alpha0, double eta_alpha, double kappa2, arma::mat& beta_prior_precision, double sigma2_prior_shape, double sigma2_prior_rate, double tau2_prior_shape, double tau2_prior_rate, double kappa2_prior_shape, double kappa2_prior_rate, double eta_alpha_prior_var, int nit, int nmc, int nthin, const arma::uvec& test_pos_TS) {

// Access the R function
//Environment global = Environment::global_env();
//Function rtrunc_norm = global["rtrunc_norm"];

int k_0 = V_mat.n_cols;
int S = y_TS.n_cols;
int T = y_TS.n_rows;
arma::vec y_long = arma::vectorise(y_TS);
arma::vec epsilon_dotdot_long = arma::vectorise(epsilon_dotdot_TS);
arma::mat tX = X.t();
arma::mat tXX = tX*X;
arma::mat tV_mat = V_mat.t();
arma::mat X_beta_long = X * beta; 
arma::mat V_psi_long = arma::vectorise(psi_Tk0*tV_mat);
arma::vec oneVecS(S, arma::fill::ones);  
arma::vec alpha_long = arma::kron(oneVecS, alpha);
arma::vec oneVecT(T, arma::fill::ones);  
arma::vec eig_value_long = arma::kron(eig_value, oneVecT);
arma::vec D_vector_full_inv_long = arma::kron(D_vector_full_inv, oneVecT);
arma::uvec pos_missing = findNaN(y_long);
arma::vec y_pred;  
arma::uvec test_pos = test_pos_TS - 1;

double sigma2_post_shape = sigma2_prior_shape + 0.5*S*T;
double tau2_post_shape = tau2_prior_shape + 0.5*S*T + 0.5*T*k_0;
double kappa2_post_shape = kappa2_prior_shape + 0.5*(T+1);
	
arma::mat mean_part = X_beta_long + V_psi_long + epsilon_dotdot_long + alpha_long;

if(pos_missing.n_elem > 0){
	y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
	y_long.elem(pos_missing) = y_pred;
}

//during the mcmc, you need to store the simulated parameters, so define storage variables
//Rcpp::NumericMatrix beta_store(nmc/nthin, X.n_cols);
//Rcpp::NumericVector sigma2_store(nmc/nthin);
//Rcpp::NumericVector tau2_store(nmc/nthin);
//Rcpp::NumericMatrix psi_store(nmc/nthin, T*k_0);
//Rcpp::NumericMatrix epsilon_dotdot_TS_sum_store(T, S);
//Rcpp::NumericMatrix alpha_store(nmc/nthin, T);
//Rcpp::NumericVector alpha0_store(nmc/nthin);
//Rcpp::NumericVector eta_alpha_store(nmc/nthin);
//Rcpp::NumericVector kappa2_store(nmc/nthin);
Rcpp::NumericMatrix pred_store(nmc/nthin, test_pos.n_elem);
Rcpp::NumericVector nlog_likelihood_store(nmc/nthin);


// Record start time
double start = static_cast<double>(clock()) / CLOCKS_PER_SEC;

for(int iter = 0; iter < (nit+nmc); iter++) {
	
	// posterior distribution of beta is Multivariate Normal
	
 	arma::vec y_beta = y_long - V_psi_long - epsilon_dotdot_long - alpha_long;	
	arma::mat beta_post_dispersion = inv_sympd(((1.0/sigma2) * tXX) + beta_prior_precision);
	arma::vec  beta_post_mean = (1.0/sigma2) * beta_post_dispersion *( tX * y_beta);
	beta = mvrnorm_chol(beta_post_mean, beta_post_dispersion);

	X_beta_long = X * beta;

	// posterior distribution of sigma2 is Inverse Gamma
	
	arma::vec residual = y_beta - X_beta_long;
	double SSR = pow(norm(residual), 2);
	double sigma2_post_scale = 1.0/(sigma2_prior_rate + 0.5*SSR);
	sigma2 = 1.0 / R::rgamma(sigma2_post_shape, sigma2_post_scale); 

	// posterior distribution of tau2 is Inverse Gamma
	double tau2_post_scale = 1.0/(tau2_prior_rate + 0.5*accu(pow(psi_Tk0, 2)*eig_value) + 0.5*accu(pow(epsilon_dotdot_TS, 2)*D_vector_full_inv));
	
	tau2 = 1.0 / R::rgamma(tau2_post_shape, tau2_post_scale);

	// posterior distribution of psi is Multivariate Normal

	arma::vec y_psi = residual + V_psi_long; 
	arma::mat y_psi_mat = reshape(y_psi, T, S);
	
	arma::vec psi_post_var = 1.0/((1.0/sigma2) + (1.0/tau2)*eig_value_long);
	arma::vec psi_post_mean = (1.0/sigma2)*(psi_post_var % arma::vectorise(y_psi_mat*V_mat));
	
	arma::vec psi_vector = psi_post_mean + arma::sqrt(psi_post_var)%arma::randn(T*k_0);
	
    psi_Tk0 = reshape(psi_vector, T, k_0);

	V_psi_long = arma::vectorise(psi_Tk0*tV_mat);

	// posterior distribution of epsilon_dotdot_long is Multivariate Normal

	arma::vec y_epsilon_dotdot;
	arma::vec epsilon_dotdot_post_mean;
	y_epsilon_dotdot = epsilon_dotdot_post_mean = (y_psi + epsilon_dotdot_long - V_psi_long);
	arma::vec epsilon_dotdot_post_var = 1.0/((1.0/sigma2) + (1.0/tau2)*D_vector_full_inv_long);
	
	epsilon_dotdot_post_mean %= (1.0/sigma2)*epsilon_dotdot_post_var;
	
	epsilon_dotdot_long = epsilon_dotdot_post_mean + arma::sqrt(epsilon_dotdot_post_var)%arma::randn(T*S);

	epsilon_dotdot_TS = reshape(epsilon_dotdot_long, T, S);

	// simulate sample of alpha0 whose posterior distribution  is normal

	double alpha0 = eta_alpha* alpha(0) + sqrt(kappa2) * arma::randn<arma::vec>(1)[0];

	arma::vec alpha_temp = arma::join_vert(arma::vec(1).fill(alpha0), alpha.rows(0, T-2));
	
	// posterior distribution of kappa2 given others is Inverse Gamma

	double kappa2_post_scale = 1.0/(kappa2_prior_rate + 0.5*(1.0 - pow(eta_alpha, 2))*pow(alpha0, 2) + 0.5*accu(pow(alpha - eta_alpha*alpha_temp, 2)) );
	
	kappa2 = 1.0 / R::rgamma(kappa2_post_shape, kappa2_post_scale);

	// posterior distribution of eta_alpha given others is Truncated Normal
	
	double lim_eta_alpha = sqrt(1.0 - pow( sqrt(1-pow(eta_alpha, 2))*arma::randu<arma::vec>(1)[0] ,2));
	
	double eta_alpha_post_var = 1.0/ (accu(pow(alpha.rows(0, T-2), 2))/kappa2 + 1.0/eta_alpha_prior_var);
	double eta_alpha_post_mean = eta_alpha_post_var * arma::as_scalar(alpha.t()*alpha_temp)/ kappa2;

	eta_alpha = trunc_rnorm(-lim_eta_alpha, lim_eta_alpha, eta_alpha_post_mean, eta_alpha_post_var);
	
	// posterior distribution of alpha given others is Normal

	arma::mat alpha_prior_precision_matrix = create_AR1_precision_mat(kappa2, eta_alpha, T);
	alpha_prior_precision_matrix.diag() += (S/sigma2)*oneVecT;
	arma::mat alpha_post_dispersion = inv_sympd( alpha_prior_precision_matrix);
	
	arma::vec y_alpha = y_epsilon_dotdot - epsilon_dotdot_long + alpha_long;
	
	arma::mat y_alpha_mat = reshape(y_alpha, T, S);
	arma::vec alpha_mean_temp = mean(y_alpha_mat, 1);
	
	arma::vec alpha_post_mean = alpha_post_dispersion * ((S/sigma2)*alpha_mean_temp);

	alpha = mvrnorm_chol(alpha_post_mean, alpha_post_dispersion);

	alpha_long = arma::kron(oneVecS, alpha);

	// predict missing values of data
	
	mean_part = X_beta_long + V_psi_long + epsilon_dotdot_long + alpha_long;
	
	if(pos_missing.n_elem > 0){
		y_pred = mean_part.elem(pos_missing) + sqrt(sigma2) * arma::randn(pos_missing.n_elem);
		y_long.elem(pos_missing) = y_pred;
	}

	if( (iter + 1) > nit & (iter + 1 - nit) % nthin == 0){
		//beta_store((iter-nit)/nthin,_) = NumericVector(beta.begin(), beta.end());
		//sigma2_store((iter-nit)/nthin) = sigma2;
		//tau2_store((iter-nit)/nthin) = tau2;
		//arma::vec psi_vec = psi_Tk0.as_col();
		//psi_store((iter-nit)/nthin,_) = NumericVector(psi_vec.begin(), psi_vec.end());
		//NumericMatrix epsilon_dotdot_TS_temp = Rcpp::wrap(epsilon_dotdot_TS);
		//epsilon_dotdot_TS_sum_store += epsilon_dotdot_TS_temp;
		//alpha_store((iter-nit)/nthin,_) = NumericVector(alpha.begin(), alpha.end());
		//alpha0_store((iter-nit)/nthin) = alpha0;
		//eta_alpha_store((iter-nit)/nthin) = eta_alpha;
		//kappa2_store((iter-nit)/nthin) = kappa2;
		arma::vec test_pred = y_long.elem(test_pos);
		pred_store((iter-nit)/nthin,_) =  NumericVector(test_pred.begin(), test_pred.end());
		nlog_likelihood_store((iter-nit)/nthin) = S*T*log(sigma2)/2.0 + accu(pow(y_long - mean_part, 2))/(2.0*sigma2);
		//if(pos_missing.n_elem > 0){
		//	pred_store((iter-nit)/nthin,_) =  NumericVector(y_pred.begin(), y_pred.end());
		//}
	}

}	

// Record end time
double end = static_cast<double>(clock()) / CLOCKS_PER_SEC;

// Calculate duration
double duration = (end - start)/60.0;

return Rcpp::List::create(//Rcpp::_["beta_draws"] = beta_store,
                          //Rcpp::_["sigma2_draws"] = sigma2_store,
						  //Rcpp::_["tau2_draws"] = tau2_store,
						  //Rcpp::_["psi_draws"] = psi_store,
						  //Rcpp::_["epsilon_dotdot_sum_draws"] = epsilon_dotdot_TS_sum_store,
						  //Rcpp::_["alpha_draws"] = alpha_store,
						  //Rcpp::_["alpha0_draws"] = alpha0_store,
						  //Rcpp::_["eta_alpha_draws"] = eta_alpha_store,
						  //Rcpp::_["kappa2_draws"] = kappa2_store,
						  Rcpp::_["nlog_likelihood_draws"] = nlog_likelihood_store,
						  Rcpp::_["pred_draws"] = pred_store,
						  Rcpp::_["mcmc_duration_in_minutes"] = duration
						  );

}
