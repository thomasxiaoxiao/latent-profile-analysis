/* Library functions to perform Bayesian LPA using the model of Newman (2025)
 *
 * Written by Mark Newman  3 JAN 2025
 */

/* Inclusions */
#include <stdlib.h>
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_sf_gamma.h>


// Function to perform MC simulation
void blpa_mcmc(int32_t ni, int32_t nj, int32_t nt[], int32_t tdim,
	       const double phi[][nj][tdim],
	       int32_t *kp, int32_t g[], int32_t h[][nj],
	       uint32_t *seedp, int32_t nsweeps, int32_t tsample,
	       int32_t permute,
	       int32_t ksample[], int32_t gsample[][ni],
	       int32_t hsample[][ni][nj])
{
  int32_t k;                // Number of groups
  int32_t kmax;             // Largest value of k so far
  int32_t *nr;              // Group sizes
  int32_t **members;        // Lists of the individuals in each group
  int32_t ***m;             // Numbers of individuals in each slot
  int32_t i,j,r,s;
  int32_t sample=0;
  double *w;                // Weights for heatbath
  gsl_rng *rng;             // Random number generator

  // Local functions are placed inside blpa_mcmc() to simplify parameter
  // passing, to speed execution by avoiding globals, and to make them
  // invisible to outside calls

  // Malloc space and assign initial values
  void _blpa_initgroups()
  {
    int32_t i,j,r;

    // Make space
    k = kmax = *kp;
    nr = calloc(ni,sizeof(int32_t));
    members = malloc(ni*sizeof(int32_t*));
    m = malloc(ni*sizeof(int32_t**));
    for (r=0; r<k; r++) {
      members[r] = malloc(ni*sizeof(int32_t));
      m[r] = malloc(nj*sizeof(int32_t*));
      for (j=0; j<nj; j++) m[r][j] = calloc(nt[j],sizeof(int32_t));
    }
    w = malloc(ni*sizeof(double));

    // Assign starting values
    for (i=0; i<ni; i++) {
      r = g[i];
      members[r][nr[r]++] = i;
      for (j=0; j<nj; j++) m[r][j][h[i][j]]++;
    }
  }


  // Free up space
  void _blpa_free()
  {
    int32_t i,j,r;

    free(w);
    for (r=0; r<kmax; r++) {
      for (j=0; j<nj; j++) free(m[r][j]);
      free(m[r]);
      free(members[r]);
    }
    free(m);
    free(members);
    free(nr);
  }


  // Perform one Monte Carlo sweep
  int32_t _blpa_sweep()
  {
    int32_t i,j,r,s,t;
    int32_t step,index;
    void *temp;
    double support,term,z,zsum;

    for (step=0; step<ni; step++) {

      // Choose a group r
      r = gsl_rng_uniform_int(rng,k);

      // Choose an individual from group r
      index = gsl_rng_uniform_int(rng,nr[r]);
      i = members[r][index];

      // Remove i from group r and update m's
      members[r][index] = members[r][--nr[r]];
      for (j=0; j<nj; j++) m[r][j][h[i][j]]--;

      // If i was the last member of r, delete the group
      if (nr[r]==0) {
	k -= 1;
	nr[r] = nr[k]; nr[k] = 0;
	temp = members[r]; members[r] = members[k]; members[k] = temp;
	temp = m[r]; m[r] = m[k]; m[k] = temp;
      }

      // Calculate the weights for moving i to each existing group, or
      // creating a new group
      support = k;
      for (j=0; j<nj; j++) {
	for (t=0,term=0.0; t<nt[j]; t++) term += phi[i][j][t];
	support *= term/nt[j];
      }
      for (s=0; s<k; s++) {
	w[s] = (double)(ni-k)/k;
	for (j=0; j<nj; j++) {
	  for (t=0,term=0.0; t<nt[j]; t++) term += (m[s][j][t]+1)*phi[i][j][t];
	  w[s] *= term/(nr[s]+nt[j]);
	}
	support += w[s];
      }

      // Pick which move to perform
      z = support*gsl_rng_uniform(rng);
      for (s=0,zsum=0.0; s<k; s++) {
	zsum += w[s];
	if (zsum>z) break;
      }

      if (s==k) {

	// Create a new group

	// If kmax increases, make space for new group
	if (kmax==k) {
	  members[k] = malloc(ni*sizeof(int32_t));
	  m[k] = malloc(nj*sizeof(int32_t*));
	  for (j=0; j<nj; j++) m[k][j] = calloc(nt[j],sizeof(int32_t));
	  kmax = k + 1;
	}

	// Place i in new group k
	members[k][0] = i;
	nr[k] = 1;

	// Select the slots
	for (j=0; j<nj; j++) {
	  for (t=0,support=0.0; t<nt[j]; t++) support += phi[i][j][t];
	  z = support*gsl_rng_uniform(rng);
	  for (t=0,zsum=0.0; t<nt[j]; t++) {
	    zsum += phi[i][j][t];
	    if (zsum>z) break;
	  }
	  h[i][j] = t;
	  m[k][j][t] = 1;
	}

	// Increase k
	k += 1;

      } else {

	// We are not creating a new group, just placing respondent i in
	// existing group s

	// Place the individual in s
	members[s][nr[s]++] = i;

	// Select the slots
	for (j=0; j<nj; j++) {

	  // Calculate support for this question
	  for (t=0,support=0.0; t<nt[j]; t++) support += (m[s][j][t]+1)*phi[i][j][t];

	  // Choose the slot and update m
	  z = support*gsl_rng_uniform(rng);
	  for (t=0,zsum=0.0; t<nt[j]; t++) {
	    zsum += (m[s][j][t]+1)*phi[i][j][t];
	    if (zsum>z) break;
	  }
	  h[i][j] = t;
	  m[s][j][t]++;
	}
      }
    }
  }


  // Randomly permute the group labels
  void _blpa_permute()
  {
    int32_t r,s;
    int32_t itemp;
    int32_t *perm;
    void *ptemp;

    // Do nothing if there is only one group
    if (k==1) return;

    // Generate a random permutation of the groups
    perm = malloc(k*sizeof(int32_t));
    for (r=1; r<k; r++) perm[r] = gsl_rng_uniform_int(rng,r+1);

    // Shuffle the groups
    for (r=1; r<k; r++) {
      s = perm[r];
      itemp = nr[r]; nr[r] = nr[s]; nr[s] = itemp;
      ptemp = m[r]; m[r] = m[s]; m[s] = ptemp;
      ptemp = members[r]; members[r] = members[s]; members[s] = ptemp;
    }

    // Free space
    free(perm);
  }


  // Main function

  // Initialize the random number generator
  rng = gsl_rng_alloc(gsl_rng_mt19937);
  gsl_rng_set(rng,*seedp);

  // Initialize the groups
  _blpa_initgroups();

  // Perform simulation and draw samples
  for (s=0; s<nsweeps; s++) {
    _blpa_sweep();
    if ((s+1)%tsample==0) {
      if (permute!=0) _blpa_permute();
      ksample[sample] = k;
      for (r=0; r<k; r++) {
	for (j=0; j<nr[r]; j++) {
	  i = members[r][j];
	  gsample[sample][i] = r;
	}
      }
      for (i=0; i<ni; i++) {
	for (j=0; j<nj; j++) {
	  hsample[sample][i][j] = h[i][j];
	}
      }
      sample++;
    }
  }

  // Record the final number of groups and state.  There is no need to
  // update the slot assignments h[][], because they are updated continuously
  // in the Monte Carlo.
  *kp = k;
  for (r=0; r<k; r++) {
    for (j=0; j<nr[r]; j++) {
      i = members[r][j];
      g[i] = r;
    }
  }

  // Generate seed for next run
  *seedp = gsl_rng_get(rng);

  // Free up space
  _blpa_free();
  gsl_rng_free(rng);
}


// Calculate consensus matrix
void blpa_cmatrix(int32_t ni, int32_t nsamples,
		  int32_t k[], int32_t g[][ni], double C[][ni])
{
  int32_t i,j,r,s;
  int32_t ii,jj;
  int32_t maxk;
  int32_t **count;
  int32_t *nr;
  int32_t **member;

  // Calculate max(k)
  for (s=maxk=0; s<nsamples; s++) {
    if (k[s]>maxk) maxk = k[s];
  }

  // Make space
  nr = malloc(maxk*sizeof(int32_t));
  member = malloc(maxk*sizeof(int32_t*));
  for (r=0; r<maxk; r++) member[r] = malloc(ni*sizeof(int32_t));
  count = malloc(ni*sizeof(int32_t*));
  for (i=0; i<ni; i++) count[i] = calloc(ni,sizeof(int32_t));

  // Now calculate the matrix
  for (s=maxk=0; s<nsamples; s++) {

    // Make lists of membership of groups
    for (r=0; r<k[s]; r++) nr[r] = 0;
    for (i=0; i<ni; i++) {
      r = g[s][i];
      member[r][nr[r]++] = i;
    }
    
    // Add up the entries
    for (r=0; r<k[s]; r++) {
      for (ii=1; ii<nr[r]; ii++) {
	i = member[r][ii];
	for (jj=0; jj<ii; jj++) {
	  j = member[r][jj];
	  count[i][j]++;
	  count[j][i]++;
	}
      }
    }
  }

  // Normalize
  for (i=0; i<ni; i++) {
    for (j=0; j<ni; j++) C[i][j] = (double)count[i][j]/nsamples;
  }

  // Free up space
  for (i=0; i<ni; i++) free(count[i]);
  free(count);
  for (r=0; r<maxk; r++) free(member[r]);
  free(member);
  free(nr);
}


// Find a consensus clustering from a set of samples using the L2 distance
// method, with a precomputed consensus matrix
int32_t blpa_consensus_pre(int32_t ni, int32_t nsamples,
			   int32_t k[], int32_t g[][ni], int32_t kvalue,
			   double C[][ni])
{
  int32_t i,j,t;
  int32_t tmin;
  double L2,lowest;

  // Find the sample with the lowest L2 distance to the consensus matrix
  lowest = nsamples*(nsamples-1)/2;
  for (t=0; t<nsamples; t++) {
    if ((kvalue==0)||(k[t]==kvalue)) {
      L2 = 0.0;
      for (i=1; i<ni; i++) {
	for (j=0; j<i; j++) {
	  if (g[t][i]==g[t][j]) L2 += (1-C[i][j])*(1-C[i][j]);
	  else L2 += C[i][j]*C[i][j];
	}
      }
      if (L2<lowest) {
	lowest = L2;
	tmin = t;
      }
    }
  }

  return tmin;
}


// Find a consensus clustering from a set of samples using the L2 distance
// method
int32_t blpa_consensus(int32_t ni, int32_t nsamples,
		       int32_t k[], int32_t g[][ni], int32_t kvalue)
{
  int32_t t;
  double *C;

  // Calculate the consensus matrix
  C = malloc(ni*ni*sizeof(double));
  blpa_cmatrix(ni,nsamples,k,g,(double(*)[])C);

  // Calculate the consensus clustering
  t = blpa_consensus_pre(ni,nsamples,k,g,kvalue,(double(*)[])C);

  // Free up space
  free(C);

  return t;
}


// Calculate the mutual information between the data and the slots for
// a set of samples
void blpa_mi(int32_t ni, int32_t nj, int32_t nt[],
	     int32_t nsamples, int32_t k[],
	     int32_t g[][ni], int32_t h[][ni][nj], double mi[])
{
  int32_t i,j,s;
  double *mi1;

  // Calculate MI for each question for a single sample
  void _blpa_mi1(int32_t k, int32_t nj,
		 int32_t g[], int32_t h[][nj], double mi[])
  {
    int32_t i,j,r,t;
    int32_t *nr,***m;
    int32_t **njt;

    // Calculate the n_r, m_rjt, and n_jt
    nr = calloc(k,sizeof(int32_t));
    m = malloc(k*sizeof(int32_t**));
    for (r=0; r<k; r++) {
      m[r] = malloc(nj*sizeof(int32_t*));
      for (j=0; j<nj; j++) m[r][j] = calloc(nt[j],sizeof(int32_t));
    }
    njt = malloc(nj*sizeof(int32_t*));
    for (j=0; j<nj; j++) njt[j] = calloc(nt[j],sizeof(int32_t));
    for (i=0; i<ni; i++) {
      r = g[i];
      nr[r]++;
      for (j=0; j<nj; j++) {
	m[r][j][h[i][j]]++;
	njt[j][h[i][j]]++;
      }
    }

    // Calculate the MI for each question
    for (j=0; j<nj; j++) {
      mi[j] = 0.0;
      for (r=0; r<k; r++) {
	for (t=0; t<nt[j]; t++) {
	  if (m[r][j][t]>0) {
	    mi[j] += m[r][j][t]*log((double)ni*m[r][j][t]/(nr[r]*njt[j][t]));
	  }
	}
      }
      mi[j] /= ni;
    }

    // Free up space
    for (r=0; r<k; r++) {
      for (j=0; j<nj; j++) free(m[r][j]);
      free(m[r]);
    }
    for (j=0; j<nj; j++) free(njt[j]);
    free(njt);
    free(m);
    free(nr);
  }

  // Main function

  // Make space
  mi1 = malloc(nj*sizeof(double));

  // Zero the sums
  for (j=0; j<nj; j++) mi[j] = 0.0;

  // Calculate sum of the contributions for each sample
  for (s=0; s<nsamples; s++) {
    _blpa_mi1(k[s],nj,g[s],h[s],mi1);
    for (j=0; j<nj; j++) mi[j] += mi1[j];
  }

  // Divide by number of samples
  for (j=0; j<nj; j++) mi[j] /= nsamples;

  // Free space
  free(mi1);
}


// Estimate the theta parameters for a sample state
void blpa_theta(int32_t ni, int32_t nj, int32_t nt[], int32_t tdim,
		const double phi[][nj][tdim],
		double tolerance, int32_t k, int32_t g[],
		double theta[][nj][tdim])
{
  int32_t i,j,r,t;
  int32_t *nr;
  double delta,dq,qsum,norm;
  double *q,***newtheta;

  // Make space
  q = malloc(tdim*sizeof(double));
  newtheta = malloc(k*sizeof(double**));
  for (r=0; r<k; r++) {
    newtheta[r] = malloc(nj*sizeof(double*));
    for (j=0; j<nj; j++) newtheta[r][j] = malloc(nt[j]*sizeof(double));
  }

  // Initialize the thetas
  for (r=0; r<k; r++) {
    for (j=0; j<nj; j++) {
      for (t=0; t<nt[j]; t++) theta[r][j][t] = 1.0/nt[j];
    }
  }

  // Count the number of observations in each component
  nr = calloc(k,sizeof(int32_t));
  for (i=0; i<ni; i++) nr[g[i]]++;

  // Main loop
  do {

    // Zero out the newthetas
    for (r=0; r<k; r++) {
      for (j=0; j<nj; j++) {
	for (t=0; t<nt[j]; t++) newtheta[r][j][t] = 0.0;
      }
    }

    // Calculate the new values
    for (i=0; i<ni; i++) {
      for (j=0; j<nj; j++) {
	for (t=0,qsum=0.0; t<nt[j]; t++) {
	  q[t] = theta[g[i]][j][t]*phi[i][j][t];
	  qsum += q[t];
	}
	norm = 1.0/(nr[g[i]]*qsum);
	for (t=0; t<nt[j]; t++) newtheta[g[i]][j][t] += norm*q[t];
      }
    }

    // Calculate delta and update the thetas
    delta = 0.0;
    for (r=0; r<k; r++) {
      for (j=0; j<nj; j++) {
	for (t=0; t<nt[j]; t++) {
	  dq = fabs(newtheta[r][j][t]-theta[r][j][t]);
	  if (dq>delta) delta = dq;
	  theta[r][j][t] = newtheta[r][j][t];
	}
      }
    }

  } while (delta>tolerance);

  // Free up space
  free(nr);
  for (r=0; r<k; r++) {
    for (j=0; j<nj; j++) free(newtheta[r][j]);
    free(newtheta[r]);
  }
  free(newtheta);
  free(q);
}
