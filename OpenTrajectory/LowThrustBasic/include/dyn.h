#ifndef DYN_H
#define DYN_H

////////////////////时间最优////////////////////

int dyn_ee_top_12d(double t, const double* x, double* dx, const void* para);

int dyn_ee_top_14d(double t, const double* x, double* dx, const void* para);

double get_lambda0_ee_top_14d_tran_rend_tf(double t, const double* x, const void* para);

double ham_ee_top_14d(double t, const double* x, const void* para);

void x2alpha_ee_top_14d(const double* x, double& pp, double& u, double* alpha, const void* para);

////////////////////燃料最优////////////////////

int dyn_ee_fop_14d(double t, const double* x, double* dx, const void* para);

void x2alpha_ee_fop_14d(const double* x, double& pp, double& u, double* alpha, const void* para);

double ham_ee_fop_14d(double t, const double* x, const void* para);

#endif
