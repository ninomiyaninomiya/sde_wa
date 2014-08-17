/*
 * sde_wa_manual_program_sa_system.h
 */
/*
 * $Source: /Users/mariko/lib/source/sde_wa/sde_wa_manual/sde_wa_manual_programs/RCS/sde_wa_manual_program_sa_system.h,v $
 * $Revision: 1.1 $
 * $Author: mariko $
 * $Date: 2011/10/25 06:47:02 $
 */

#ifndef _SDE_WA_MANUAL_PROGRAM_SA_SYSTEM_H_
#define _SDE_WA_MANUAL_PROGRAM_SA_SYSTEM_H_

#ifndef M_PIl
#define M_PIl (3.1415926535897932384626433832795029)
#endif

int sa_V_0(const double y[], double dy[], void *params);
int sa_V_1(const double y[], double dy[], void *params);
int sa_V_2(const double y[], double dy[], void *params);

int diff_sa_V_1(const double y[], double *dVdy[], void *params);
int diff_sa_V_2(const double y[], double *dVdy[], void *params);

int exp_sa_sVy_0(double s, const double y[], double dy[], 
		 void *params);
int exp_sa_sVy_1(double s, const double y[], double dy[], 
		 void *params);
int exp_sa_sVy_2(double s, const double y[], double dy[], 
		 void *params);

/* declaration of f : not to be included in SDE_WA_SYSTEM */
double pf_f(double x, double K);

#endif
