#include <Rcpp.h>
using namespace Rcpp;



////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////// General helper functions   //////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////


// [[Rcpp::export]]
double quadform(NumericMatrix Wtriplet, NumericVector Wtripletsum, const int n_triplet, const int nsites, 
                    NumericVector phi, NumericVector theta, double rho)
{
// Compute a quadratic form for the random effects
// Create new objects 
double tau2_posteriorscale;
double tau2_quadform = 0, tau2_phisq = 0;
int row, col;
   
   
// Compute the off diagonal elements of the quadratic form
     for(int l = 0; l < n_triplet; l++)
     {
     row = Wtriplet(l,0) - 1;
     col = Wtriplet(l,1) - 1;
     tau2_quadform = tau2_quadform + phi[(Wtriplet(l,0) - 1)] * theta[(Wtriplet(l,1) - 1)] * Wtriplet(l,2); 
     }
 
 
 // Compute the diagonal elements of the quadratic form          
     for(int l = 0; l < nsites; l++)
     {
     tau2_phisq = tau2_phisq + phi[l] * theta[l] * (rho * Wtripletsum[l] + 1 - rho);    
     }
           
     
// Compute the quadratic form
tau2_posteriorscale = 0.5 * (tau2_phisq - rho * tau2_quadform);

 
// Return the simulated value
return tau2_posteriorscale;
}

// [[Rcpp::export]]
NumericMatrix gaussianar1car0timeupdate(NumericMatrix Wtriplet, NumericMatrix Wbegfin, 
                                   NumericVector Wtripletsum, const int nsites, const int ntime,
                                   NumericMatrix phi, double tau2, double nu2, double gamma, double rho, 
                                   NumericMatrix offset, NumericVector denoffset)
{    
  ///////////////////////////////////////////    
  // Specify variables needed in the function
  ///////////////////////////////////////////
  double temp, priormean, priormeantemp1, priormeantemp2, priorvar,priorvardenom;
  double propphi, fcvar, fcmean; 
  NumericMatrix phinew(nsites,ntime);
  phinew = phi;
  int row, rowstart, rowend;
  
  
  //////////////////////////////////////////////
  // Update the random effects at time 0 in turn
  //////////////////////////////////////////////
  for(int j = 0; j < nsites; j++)
  {
    // calculate prior mean and variance
    priorvardenom = denoffset[j];
    priorvar = tau2 / priorvardenom;
    priormeantemp1 = gamma * denoffset[j] * (phinew(j,1));
    rowstart = Wbegfin(j,0) - 1;
    rowend = Wbegfin(j,1);
    priormeantemp2 = 0;
    for(int l = rowstart; l < rowend; l++)
    {
      row = Wtriplet(l,1) - 1;
      temp = Wtriplet(l, 2) * ( phinew(row,0) - gamma * (phinew(row,1)));   
      priormeantemp2 = priormeantemp2 + temp; 
    }
    priormean = (priormeantemp1 + rho * priormeantemp2) / priorvardenom; 
    
    // Compute the full conditional and update phi
    fcvar = 1 / (1 / priorvar + 1 / nu2);
    fcmean = fcvar * (priormean / priorvar +  offset(j,0)/ nu2);
    propphi = rnorm(1, fcmean, sqrt(fcvar))[0];
    phinew(j,0) = propphi;
  }
  
  return phinew;
  
}

// [[Rcpp::export]]
NumericMatrix gaussianar1carupdate(NumericMatrix Wtriplet, NumericMatrix Wbegfin, 
                                   NumericVector Wtripletsum, const int nsites, const int ntime,
                                   NumericMatrix phi, double tau2, double nu2, double gamma, double rho, 
                                   NumericMatrix offset, NumericVector denoffset)
{    
  ///////////////////////////////////////////    
  // Specify variables needed in the function
  ///////////////////////////////////////////
  double temp, priormean, priormeantemp1, priormeantemp2, priorvar,priorvardenom;
  double propphi, fcvar, fcmean; 
  NumericMatrix phinew(nsites,ntime);
  phinew = phi;
  int row, rowstart, rowend;
  
  
  //////////////////////////////////////////////////////
  // Update the random effects at times 1 to N-1 in turn
  //////////////////////////////////////////////////////
  for(int t = 1; t < (ntime-1); t++)
  {
    for(int j = 0; j < nsites; j++)
    {
      // calculate prior mean and variance
      priorvardenom = denoffset[j] * (1 + pow(gamma,2));
      priorvar = tau2 / priorvardenom;
      priormeantemp1 = gamma * denoffset[j] * (phinew(j,(t-1)) + phinew(j, (t+1)));
      rowstart = Wbegfin(j,0) - 1;
      rowend = Wbegfin(j,1);
      priormeantemp2 = 0;
      for(int l = rowstart; l < rowend; l++)
      {
        row = Wtriplet(l,1) - 1;
        temp = Wtriplet(l, 2) * ((1 + pow(gamma,2)) * phinew(row,t) - gamma * (phinew(row,(t-1)) + phinew(row,(t+1))));   
        priormeantemp2 = priormeantemp2 + temp; 
      }
      priormean = (priormeantemp1 + rho * priormeantemp2) / priorvardenom; 
      
      // Compute the full conditional and update phi
      fcvar = 1 / (1 / priorvar + 1 / nu2);
      fcmean = fcvar * (priormean / priorvar +  offset(j,t)/ nu2);
      propphi = rnorm(1, fcmean, sqrt(fcvar))[0];
      phinew(j,t) = propphi;
    }
  }
  
  
  
  //////////////////////////////////////////////
  // Update the random effects at time N in turn
  //////////////////////////////////////////////
  for(int j = 0; j < nsites; j++)
  {
    // calculate prior mean and variance
    priorvardenom = denoffset[j];
    priorvar = tau2 / priorvardenom;
    priormeantemp1 = gamma * denoffset[j] * (phinew(j,(ntime-2)));
    rowstart = Wbegfin(j,0) - 1;
    rowend = Wbegfin(j,1);
    priormeantemp2 = 0;
    for(int l = rowstart; l < rowend; l++)
    {
      row = Wtriplet(l,1) - 1;
      temp = Wtriplet(l, 2) * (phinew(row,(ntime-1)) - gamma * (phinew(row,(ntime-2))));   
      priormeantemp2 = priormeantemp2 + temp; 
    }
    priormean = (priormeantemp1 + rho * priormeantemp2) / priorvardenom; 
    
    // Compute the full conditional and update phi
    fcvar = 1 / (1 / priorvar + 1 / nu2);
    fcmean = fcvar * (priormean / priorvar +  offset(j,(ntime-1))/ nu2);
    propphi = rnorm(1, fcmean, sqrt(fcvar))[0];
    phinew(j,(ntime-1)) = propphi;
  }
  
  return phinew;
}


// [[Rcpp::export]]
double tauquadformcompute(NumericMatrix Wtriplet, NumericVector Wtripletsum, const int n_triplet, 
                          const int nsites, const int ntime, NumericMatrix phi, double rho, double gamma)
{    
  NumericVector temp(nsites);
  double num=0;
  
  // Compute the sum of quadratic forms for updating tau
  temp = phi(_,0);
  num = (1 + pow(gamma,2)) * quadform(Wtriplet, Wtripletsum, n_triplet, nsites, temp, temp, rho);
  
  for(int t = 1; t < ntime; t++)
  {
    temp = phi(_,t) - gamma * phi(_,(t-1));  
    num = num + quadform(Wtriplet, Wtripletsum, n_triplet, nsites, temp, temp, rho);
  }
  
  
  return num;
}



// [[Rcpp::export]]
List gammaquadformcompute(NumericMatrix Wtriplet, NumericVector Wtripletsum, 
                          const int n_triplet, const int nsites, const int ntime, NumericMatrix phi, double rho)
{    
  NumericVector phi_t(nsites), phi_tminus1(nsites);
  double gamma_square_coefficient=0, gamma_coefficient=0;
  
  // Compute sum_{t = 1}^{T-1} \phi_{*t}^T L \phi_{*t} the coefficient of \gamma^2
  for(int t = 1; t < (ntime-1); t++)
  {
    phi_t = phi(_,t);
    gamma_square_coefficient = gamma_square_coefficient + 2 * quadform(Wtriplet, Wtripletsum, n_triplet, nsites, phi_t, phi_t, rho);    
  }
  

  // Compute the sum of quadratic forms for updating gamma
  for(int t = 1; t < ntime; t++)
  {
    phi_t = phi(_,t);
    phi_tminus1 = phi(_,(t-1));    
    gamma_coefficient = gamma_coefficient + 2 * quadform(Wtriplet, Wtripletsum, n_triplet, nsites, phi_tminus1, phi_t, rho);    
  }
  
  
  List out(2);
  out[0] = gamma_square_coefficient;
  out[1] = gamma_coefficient;
  
  return out;
}




// [[Rcpp::export]]
NumericMatrix gaussianindependentcarupdate(NumericMatrix Wtriplet, NumericMatrix Wbegfin, NumericVector Wtripletsum, const int nsites, const int ntime, NumericMatrix phi, double tau2, double nu2, double rho, NumericMatrix offset, NumericVector denoffset)
{    
  ///////////////////////////////////////////    
  // Specify variables needed in the function
  ///////////////////////////////////////////
  double temp, priormean, priormeantemp, priorvar, priorvardenom;
  double propphi, fcvar, fcmean; 
  NumericMatrix phinew(nsites,ntime);
  phinew = phi;
  int row, rowstart, rowend;
  
  //////////////////////////////////////////////////////
  // Update the random effects at all time points
  //////////////////////////////////////////////////////

  for(int t = 0; t < ntime; t++)
  {

    for(int j = 0; j < nsites; j++)
    {

      // calculate prior mean and variance
      priorvardenom = denoffset[j];
      priorvar = tau2 / priorvardenom;
      rowstart = Wbegfin(j,0) - 1;
      rowend = Wbegfin(j,1);
      priormeantemp = 0;
      for(int l = rowstart; l < rowend; l++)
      {
        row = Wtriplet(l,1) - 1;
        temp = Wtriplet(l, 2) * phinew(row,t); 
        priormeantemp = priormeantemp + temp; 
      }
      priormean = (rho * priormeantemp) / priorvardenom;   
      
      // Compute the full conditional and update phi
      fcvar = 1 / (1 / priorvar + 1 / nu2);
      fcmean = fcvar * (priormean / priorvar +  offset(j,t)/ nu2);
      propphi = rnorm(1, fcmean, sqrt(fcvar))[0];
      phinew(j,t) = propphi;
 
	}
  }
  
return phinew;

}