/*
 * sde_wa_manual_program_ah_nn.c
 */
/*
 * $Source: /Users/mariko/lib/source/sde_wa/sde_wa_manual/sde_wa_manual_programs/RCS/sde_wa_manual_program_ah_nn.c,v $
 * $Revision: 1.7 $
 * $Author: mariko $
 * $Date: 2011/11/29 10:48:07 $
 */

#include <stdlib.h> /* for malloc */
#include <stdio.h>
#include <math.h>
#include <gsl/gsl_qrng.h>
#include <sde_wa.h>
#include "sde_wa_manual_program_ah_system.h"

int main(void){
  
  enum ALG alg = N_N;
  int m_moment = 7; /* Romberg */
  int M = 10000;
  int n = 4;
  double x0=1.0;
  double x1=0.09;
  double K = 1.05;
  
  int neg_event_counter=0;
  
  struct AH_params ah_params;
  double alpha = 2.0;
  double beta = 0.1;  /** beta of the heston model **/
  double rho = 0.0;
  double theta = 0.09;      /** theta of the heston model **/
  double mu=0.05;
  
  
  ah_params.alpha=alpha;
  ah_params.beta=beta;
  ah_params.mu=mu;
  ah_params.rho=rho;
  ah_params.theta=theta;
 
  {
    
    SDE_WA_SYSTEM *sde;
    SDE_WA_SLTN *sl;
    double *sp; 
    double **x;
    double **xR; 
    double sum;
    double dt=1.0/(double)n;
    gsl_qrng *q;
    double *u_seq1, *u_seq2, *n_seq1, *n_seq2;
    double rom_weight1=4.0/3.0;
    double rom_weight2=1.0/3.0;
    int i,k;
    double *tmp_pt;
     
    sde=alloc_SDE_WA_SYSTEM(3, 2, &ah_params);
    sde->sde_type=STR;

    sde->V[0]=ah_str_V_0;
    sde->V[1]=ah_V_1;
    sde->V[2]=ah_V_2;
    
    sde->drift_corrector[0]=NULL;
    sde->drift_corrector[1]=diff_ah_V_1; /* for EM */
    sde->drift_corrector[2]=diff_ah_V_2; /* for EM */
    
    sde->exp_sV[0]=exp_ah_sVy_0; /* for NV */
    sde->exp_sV[1]=exp_ah_sVy_1; /* for NV */
    sde->exp_sV[2]=exp_ah_sVy_2; /* for NV */

 
    sl=alloc_SDE_WA_SLTN(alg, m_moment, sde);
    sp=(double *)malloc(sizeof(double)*sde->dim_BM*2);

    
    u_seq1=(double *)malloc(sizeof(double)*(n+n/2)*sde->dim_BM*2);
    u_seq2=u_seq1+(n+n/2)*sde->dim_BM;
    n_seq1=(double *)malloc(sizeof(double)*(n+n/2)*sde->dim_BM*2);
    n_seq2=n_seq1+(n+n/2)*sde->dim_BM;
    

    x=(double **)malloc(sizeof(double *)*2);
    for (i=0; i<2; i++) x[i]=(double *)malloc(sizeof(double)*sde->dim_y);

    xR=(double **)malloc(sizeof(double *)*2);
    for (i=0; i<2; i++) xR[i]=(double *)malloc(sizeof(double)*sde->dim_y);

    /* sobol seq. => seq.dim.<=40*/
    q=gsl_qrng_alloc(gsl_qrng_sobol, (n+n/2)*sde->dim_BM*2);
    
    
    int neg_except_flag=0;
    for (neg_except_flag=0, sum=0.0, i=0; i < M; i++){
      
      gsl_qrng_get(q, u_seq1);
      
      for (k=0; k<n+n/2; k++){
	n_seq1[k] = sqrt(-2.0*log(u_seq1[k]))*cos(2.0*M_PIl*u_seq2[k]);
	n_seq2[k] = sqrt(-2.0*log(u_seq1[k]))*sin(2.0*M_PIl*u_seq2[k]);
      }/* for k */
      
      dt=1.0/(double)n;

      for (x[0][0]=x0, x[0][1]=x1, x[0][2]=0.0, k=0; k< n; k++){

	sp[0]=n_seq1[k];
	sp[1]=n_seq1[n+n/2+k];
	sp[2]=n_seq2[k];
	sp[3]=n_seq2[n+n/2+k];
	
	next_SDE_WA(sl, dt, x[0], x[1], sp);
	
	if (x[1][1] < 0.0) {
	    neg_except_flag=1; break;
	}

	tmp_pt=x[0];
	x[0]=x[1];
	x[1]=tmp_pt;

      }/* for k */

      if (neg_except_flag) {
	i-=1; neg_except_flag=0; neg_event_counter++; 
	continue; 
      }

      
      dt=2.0/(double)n;
      for (xR[0][0]=x0, xR[0][1]=x1, xR[0][2]=0.0, k=0; k< n/2; k++){
	
	sp[0]=n_seq1[n+k];
	sp[1]=n_seq1[n+n/2+k];
	sp[2]=n_seq2[n+k];
	sp[3]=n_seq2[n+n/2+k];
	

	next_SDE_WA(sl, dt, xR[0], xR[1], sp);
	

	if(xR[1][1] < 0.0) {
	  neg_except_flag=1; break;
	}
	
	tmp_pt=xR[0];
	xR[0]=xR[1];
	xR[1]=tmp_pt;

      } /* for k */
     
      if (neg_except_flag) {
	i-=1; neg_except_flag=0; neg_event_counter++; continue;
      }

      sum+=rom_weight1*asian_heston_call_payoff(x[0][2], K)
	-rom_weight2*asian_heston_call_payoff(xR[0][2], K);

      
    } /* for i */


    free_SDE_WA_SLTN(sl);
    free_SDE_WA_SYSTEM(sde);

    printf("\n%.12e\n", sum/(double)M);
    
  }
  
  return SDE_WA_SUCCESS;
  
}

