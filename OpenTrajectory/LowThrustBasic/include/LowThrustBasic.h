#ifndef LOWTHRUSTBASIC_H
#define LOWTHRUSTBASIC_H

#include <iostream>

enum FopHomoType {
	QS,
	LS,
	HTS,
	L2S
};

class LowThrustBasic
{
public:
	double m_mu; // 引力系数，国际单位
	double m_LUnit; // 长度归一化单位
	double m_TUnit; // 时间归一化单位
	double m_VUnit; // 速度归一化单位
	double m_AUnit; // 加速度归一化单位
	double m_MUnit; // 质量归一化单位

	const double m_muNU;

	// 归一化单位
	double m_m0;
	double m_Tmax;
	double m_Isp;
	double m_g0;
	double m_t0;
	double m_tf;
	double m_ees[6];
	double m_eet[6];

	double m_ode45_top_abs_tol;
	double m_ode45_top_rel_tol;
	double m_shoot_top_tol;
	double m_ode45_fop_abs_tol;
	double m_ode45_fop_rel_tol;
	double m_shoot_fop_tol;

	double TOL_global;

	static FopHomoType fop_homo_flag;

	double m_epsi_fop;
	double m_lambda0_fop;

	double m_TofTop;
	int    m_RoundsTopRend;
	double m_DthetaTopRend;
	double m_LongitudeTopFixed;

public:
	LowThrustBasic();
	void set_normalization_unit(double mu, double LU, double mass);
	void set_parameters(double m0, double Tmax, double Isp, double g0); // 输入为国际单位

	void set_ee(const double* ees, const double* eet);
	void set_ee_by_rv(const double* rvs, const double* rvt, int Nrev = 0);
	void set_ee_by_coe(const double* coes, const double* coet, int Nrev = 0);

	////////////////////时间最优////////////////////

	int solve_ee_top_tran(double tof_guess, double* lambda);
	int solve_ee_top_tran_initial_guess(double* lambda);
	int homotopy_Tmax_ee_top_tran(double T_success, double T_target, double* lambda);

	int solve_ee_top_rend(double tof_guess, double* lambda, int rounds = 0, double dtheta = 0.0);
	int solve_ee_top_rend_initial_guess(double* lambda, int rounds = 0, double dtheta = 0.0);

	int solve_ee_top_fixed_initial_guess(double* lambda);
	int homotopy_Longitude_ee_top_fixed(double L_success, double L_target, double* lambda);
	int ee_top_fixed_to_better_tran(const double* lambda, double& tbest, double* lambda_best, double& Lbest);
	int search_optimal_Longitude_ee_top_fixed(double* lambda);

	void result_ee_top_tran_rend(const double* lambda, double& Ls, double& lambda_m, double& lambda0);
	void output_ee_top_14d_core(double time, const double* xx, FILE* fid) const;
	void output_ee_top_14d_interval(const double* xxs, double* xxt, const char* filename, double t0, double tf);
	void output_ee_top_14d(const double* lambda, const char* filename, double lambdam, double lambda0);

	int solve_ee_top_tran_global(double* lambda);

	////////////////////燃料最优////////////////////

	int solve_ee_fop_tran(double epsi, double* lambda, double& mf);
	int solve_ee_fop_tran_initial_guess(double epsi, double* lambda, double& mf);
	int homotopy_ee_fop_tran(double epsi_success, double epsi_target, double* lambda, double& mf);
	int solve_ee_fop_tran_best(double epsi_start, double epsi_target, double* lambda_best, double& mf_best, int nmax = 5);

	int solve_ee_fop_rend(double epsi, double* lambda, double& mf);
	int solve_ee_fop_rend_initial_guess(double epsi, double* lambda, double& mf);
	int homotopy_ee_fop_rend(double epsi_success, double epsi_target, double* lambda, double& mf);

	void result_ee_fop(double epsi, const double* lambda, double& Ls);
	void output_ee_fop_14d_core(double time, const double* xx, FILE* fid) const;
	void output_ee_fop_14d(double epsi, const double* lambda, const char* filename);
};

#endif
