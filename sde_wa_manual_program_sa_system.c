/*
 * sde_wa_manual_program_sa_system.c
 */
/*
 * $Source: /Users/mariko/lib/source/sde_wa/sde_wa_manual/sde_wa_manual_programs/RCS/sde_wa_manual_program_sa_system.c,v $
 * $Revision: 1.2 $
 * $Author: mariko $
 * $Date: 2011/11/24 03:34:10 $
 */

#include <sde_wa.h>
int sa_V_0(const double y[], double dy[], void *params){
  
  dy[0]=0.0;
  dy[1]=0.0;
  dy[2]=0.0;
  
  return SDE_WA_SUCCESS;
  
}

int sa_V_1(const double y[], double dy[], void *params){

  dy[0]=1.0;
  dy[1]=0.0;
  dy[2]=0.5*y[1];
  
  return SDE_WA_SUCCESS;
}

int sa_V_2(const double y[], double dy[], void *params){

  dy[0]=0.0;
  dy[1]=1.0;
  dy[2]=-0.5*y[0];
  
  return SDE_WA_SUCCESS;
}

int diff_sa_V_1(const double y[], double *dVdy[], void *params){
  dVdy[0][0]=0.0;
  dVdy[0][1]=0.0;
  dVdy[0][2]=0.0;
  
  dVdy[1][0]=0.0;
  dVdy[1][1]=0.0;
  dVdy[1][2]=0.0;
  
  dVdy[2][0]=0.0;
  dVdy[2][1]=0.5;
  dVdy[2][2]=0.0;
  
  return SDE_WA_SUCCESS;
}

int diff_sa_V_2(const double y[], double *dVdy[], void *params){
  dVdy[0][0]=0.0;
  dVdy[0][1]=0.0;
  dVdy[0][2]=0.0;
  
  dVdy[1][0]=0.0;
  dVdy[1][1]=0.0;
  dVdy[1][2]=0.0;
  
  dVdy[2][0]=-0.5;
  dVdy[2][1]=0.0;
  dVdy[2][2]=0.0;
  
  return SDE_WA_SUCCESS;
}

int exp_sa_sVy_0(double s, const double y[], double dy[], 
	      void *params){
  dy[0]=y[0];
  dy[1]=y[1];
  dy[2]=y[2];
  
  return SDE_WA_SUCCESS;
}

int exp_sa_sVy_1(double s, const double y[], double dy[], 
	      void *params){
  dy[0]=y[0]+s;
  dy[1]=y[1];
  dy[2]=y[2]+0.5*y[1]*s;
  
  return SDE_WA_SUCCESS;
}

int exp_sa_sVy_2(double s, const double y[], double dy[], 
	      void *params){
  dy[0]=y[0];
  dy[1]=y[1]+s;
  dy[2]=y[2]-0.5*y[0]*s;
  
  return SDE_WA_SUCCESS;
}


/* def. of f */
double pf_f(double x, double K){
  return (x > K)? x-K : 0.0;
}
