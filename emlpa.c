/* Library functions to perform LPA using the EM algorithm of Newman (2025)
 *
 * Written by Mark Newman  17 JAN 2025
 */

/* Inclusions */
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include <gsl/gsl_rng.h>


// Helper function for qsort
int32_t _emlpa_compar(const void *x1p, const void *x2p)
{
  double x1,x2;

  x1 = *(double*)x1p;
  x2 = *(double*)x2p;
  if (x1>x2) return 1;
  if (x1<x2) return -1;
  return 0;
}


// Generate uniform Dirichlet random numbers
static void _emlpa_dirichlet(int32_t n, double *x, gsl_rng *rng)
{
  int r;
  double *div;
  
  div = malloc((n+1)*sizeof(double));
  div[0] = 0.0; div[n] = 1.0;
  for (r=1; r<n; r++) div[r] = gsl_rng_uniform(rng);
  qsort(div,n,sizeof(double),_emlpa_compar);
  for (r=0; r<n; r++) x[r] = div[r+1] - div[r];
  free(div);
}


// Malloc space and assign initial values
static void _emlpa_initgroups(int32_t k, int32_t ni, int32_t nj, int32_t nt[], int32_t tdim,
                              double **pi, double **oldpi, double *****Q, 
                              double theta[][nj][tdim], gsl_rng *rng)
{
  int32_t i,j,r;

  // Make space
  *pi = malloc(k*sizeof(double));
  *oldpi = malloc(k*sizeof(double));
  *Q = malloc(ni*sizeof(double***));
  for (i=0; i<ni; i++) {
    (*Q)[i] = malloc(nj*sizeof(double**));
    for (j=0; j<nj; j++) {
      (*Q)[i][j] = malloc(k*sizeof(double*));
      for (r=0; r<k; r++) (*Q)[i][j][r] = malloc(tdim*sizeof(double));
    }
  }

  // Assign starting values
  _emlpa_dirichlet(k, *pi, rng);
  for (r=0; r<k; r++) {
    for (j=0; j<nj; j++) _emlpa_dirichlet(nt[j], theta[r][j], rng);
  }
}


// Free up space
static void _emlpa_free(int32_t ni, int32_t nj, int32_t k, double *pi, double *oldpi, double ****Q)
{
  int32_t i,j,r;

  for (i=0; i<ni; i++) {
    for (j=0; j<nj; j++) {
      for (r=0; r<k; r++) free(Q[i][j][r]);
      free(Q[i][j]);
    }
    free(Q[i]);
  }
  free(Q);
  free(oldpi);
  free(pi);
}


// Perform EM algorithm
void emlpa_em(int32_t k, int32_t ni, int32_t nj, int32_t nt[], int32_t tdim,
	      const double phi[][nj][tdim],
	      uint32_t *seedp, int32_t maxiter, double tolerance, 
              double q[][k], double theta[][nj][tdim])
{
  int32_t i,j,r,t;
  int32_t step;
  double sum,norm,delta,dpi;
  double *pi,*oldpi;        // Priors on component assignments
  double ****Q;             // Intermediate probabilities for EM algorithm
  gsl_rng *rng;             // Random number generator

  // Initialize the random number generator
  rng = gsl_rng_alloc(gsl_rng_mt19937);
  gsl_rng_set(rng,*seedp);

  // Initialize the groups
  _emlpa_initgroups(k, ni, nj, nt, tdim, &pi, &oldpi, &Q, theta, rng);

  // Main loop
  for (step=0; step<maxiter; step++) {

    // Save the old values of pi
    for (r=0; r<k; r++) oldpi[r] = pi[r];

    // Calculate the q variables
    for (i=0; i<ni; i++) {
      for (r=0,norm=0.0; r<k; r++) {
	q[i][r] = pi[r];
	for (j=0; j<nj; j++) {
	  for (t=0,sum=0.0; t<nt[j]; t++) sum += theta[r][j][t]*phi[i][j][t];
	  q[i][r] *= sum;
	}
	norm += q[i][r];
      }
      for (r=0; r<k; r++) q[i][r] /= norm;
    }

    // Calculate the Q variables
    for (i=0; i<ni; i++) {
      for (j=0; j<nj; j++) {
	for (r=0; r<k; r++) {
	  for (t=0,norm=0.0; t<nt[j]; t++) {
	    Q[i][j][r][t] = theta[r][j][t]*phi[i][j][t];
	    norm += Q[i][j][r][t];
	  }
	  for (t=0; t<nt[j]; t++) Q[i][j][r][t] /= norm;
	}
      }
    }

    // Calculate unnormalized update of pi
    for (r=0,norm=0.0; r<k; r++) {
      for (i=0,sum=0.0; i<ni; i++) sum += q[i][r];
      pi[r] = sum;
      norm += sum;
    }

    // Calculate updated theta
    for (r=0; r<k; r++) {
      for (j=0; j<nj; j++) {
	for (t=0; t<nt[j]; t++) {
	  for (i=0,sum=0.0; i<ni; i++) sum += q[i][r]*Q[i][j][r][t];
	  theta[r][j][t] = sum/pi[r];
	}
      }
    }

    // Normalize pi
    for (r=0; r<k; r++) pi[r] /= norm;

    // Convergence test
    for (r=0,delta=0.0; r<k; r++) {
      dpi = fabs(pi[r]-oldpi[r]);
      if (dpi>delta) delta = dpi;
    }
    if (delta<tolerance) break;
  }

  // Generate seed for next run
  *seedp = gsl_rng_get(rng);

  // Free up space
  _emlpa_free(ni, nj, k, pi, oldpi, Q);
  gsl_rng_free(rng);
}