/*
 * sde_wa_manual_program_sa_nn.c
 */
/*
 * $Source: /Users/mariko/lib/source/sde_wa/sde_wa_manual/sde_wa_manual_programs/RCS/sde_wa_manual_program_sa_nn.c,v $
 * $Revision: 1.4 $
 * $Author: mariko $
 * $Date: 2011/11/24 03:34:47 $
 */

#include <stdlib.h> /* for malloc */
#include <stdio.h>
#include <math.h>
#include <gsl/gsl_qrng.h>
#include <sde_wa.h>
#include "sde_wa_manual_program_sa_system.h"


int main (void){
  
  enum ALG alg = N_N;
  int m_moment = 5;
  int M = 100000;
  int n = 4;
  double x0=0.0;
  double x1=0.0;
  double K=0.5;

  {
    SDE_WA_SYSTEM *sde;
    SDE_WA_SLTN *sl;
    double *sp;
    double **x;
    double sum;
    double dt=1.0/(double)n;
    gsl_qrng *q;
    double *u_seq1, *u_seq2;
    double *n_seq1, *n_seq2;
    int i, k;
    double *tmp_pt;

    sde=alloc_SDE_WA_SYSTEM(3, 2, NULL);
    sde->sde_type=STR; 
    sde->V[0]=sa_V_0;
    sde->V[1]=sa_V_1;
    sde->V[2]=sa_V_2;
    sde->drift_corrector[0]=NULL;
    sde->drift_corrector[1]=NULL;
    sde->drift_corrector[2]=NULL;
    sde->exp_sV[0]=NULL;
    sde->exp_sV[1]=NULL;
    sde->exp_sV[2]=NULL;
    
    sl=alloc_SDE_WA_SLTN(alg, m_moment, sde);
    sp=(double *)malloc(sizeof(double)*sde->dim_BM*2);

    u_seq1=(double *)malloc(sizeof(double)*2*n*sde->dim_BM);
    u_seq2=u_seq1+n*sde->dim_BM;
    n_seq1=(double *)malloc(sizeof(double)*2*n*sde->dim_BM);
    n_seq2=n_seq1+n*sde->dim_BM;

    x=(double **)malloc(sizeof(double *)*2);
    for (i=0; i<2; i++) x[i]=(double *)malloc(sizeof(double)*sde->dim_y);

    /* sobol seq. => seq.dim.<=40*/
    q=gsl_qrng_alloc(gsl_qrng_sobol, 2*n*sde->dim_BM);

    for (sum=0.0, i=0; i< M; i++){
      
      gsl_qrng_get(q, u_seq1);
       
      for (k=0; k<n*sde->dim_BM; k++){
	n_seq1[k] = sqrt(-2.0*log(u_seq1[k]))*cos(2.0*M_PIl*u_seq2[k]);
	n_seq2[k] = sqrt(-2.0*log(u_seq1[k]))*sin(2.0*M_PIl*u_seq2[k]);
      }/* for k */
      
      for (x[0][0]=x0, x[0][1]=x1, x[0][2]=0.0, k=0; k<n; k++){
	sp[0]=n_seq1[k];
	sp[1]=n_seq1[n+k];
	sp[2]=n_seq2[k];
	sp[3]=n_seq2[n+k];

	next_SDE_WA(sl, dt, x[0], x[1], sp);
	
	tmp_pt=x[0];
	x[0]=x[1];
	x[1]=tmp_pt;
	
      }/* for k */
      
      sum +=pf_f(x[0][2], K);
    }/* for i */
    

    free_SDE_WA_SLTN(sl);
    free_SDE_WA_SYSTEM(sde);
    
    printf("\n%.12e\n", sum/(double)M);
    
  }
  
  return SDE_WA_SUCCESS;
  
}
