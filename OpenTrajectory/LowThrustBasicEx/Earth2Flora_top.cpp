#include "LowThrustBasicEx.h"

// Converts classical elements from degrees and mean anomaly to radians and true anomaly.
void coeM2coef(double* coef, const double* coeM)
{
	int flag;

	coef[0] = coeM[0];
	coef[1] = coeM[1];
	coef[2] = coeM[2] * D2R;
	coef[3] = coeM[3] * D2R;
	coef[4] = coeM[4] * D2R;
	coef[5] = M2E(flag, coeM[5] * D2R, coef[1]);
	coef[5] = E2f(flag, coef[5], coef[1]);
}

// Solves and outputs Earth-to-Flora minimum-time transfer and rendezvous examples.
void test_Earth2Flora_top()
{
	double Tmax = 0.1;
	double InitialMass = 2000.0;
	double Isp = 3000.0;
	double g0 = 9.80665;

	LowThrustBasic Earth2Flora;
	Earth2Flora.set_normalization_unit(GMofSun, AU, InitialMass);
	Earth2Flora.set_parameters(InitialMass, Tmax, Isp, g0);

	double coe_original_earth[6] =
	{
		0.999402, 0.016108, 3.106854e-3, 172.238316, 289.44229, 18.333049
	};
	double coe_original_flora[6] =
	{
		2.201732, 0.156067, 5.888719, 110.872513, 285.550218, 136.258534
	};
	double coe_earth[6], coe_flora[6];
	coeM2coef(coe_earth, coe_original_earth);
	coeM2coef(coe_flora, coe_original_flora);
	Earth2Flora.set_ee_by_coe(coe_earth, coe_flora);

	std::cout << "\n========== Earth -> Flora / Time Optimal ==========" << std::endl;

	std::cout << "\n[Transfer]" << std::endl;
	double lambda_tran[7], Ls_tran, lambda_m_tran, lambda0_tran;
	double tof_guess_tran = 10.0 * D2PI;
	int flag = Earth2Flora.solve_ee_top_tran(tof_guess_tran, lambda_tran);
	std::cout << "transfer status: " << flag << std::endl;
	if (flag)
	{
		std::cout << "transfer time: " << lambda_tran[6] * Earth2Flora.m_TUnit / Day2Second << " day." << std::endl;
		Earth2Flora.result_ee_top_tran_rend(
			lambda_tran, Ls_tran, lambda_m_tran, lambda0_tran);
		Earth2Flora.output_ee_top_14d(
			lambda_tran, "./output/Earth2Flora_top_tran.txt", lambda_m_tran, lambda0_tran);
	}

	std::cout << "\n[Rendezvous]" << std::endl;
	double lambda_rend[7], Ls_rend, lambda_m_rend, lambda0_rend;
	double tof_guess_rend = 10.0 * D2PI;
	flag = Earth2Flora.solve_ee_top_rend(tof_guess_rend, lambda_rend, 2, 0.0);
	std::cout << "rendezvous status: " << flag << std::endl;
	if (flag)
	{
		std::cout << "rendezvous time: " << lambda_rend[6] * Earth2Flora.m_TUnit / Day2Second << " day." << std::endl;
		Earth2Flora.result_ee_top_tran_rend(
			lambda_rend, Ls_rend, lambda_m_rend, lambda0_rend);
		Earth2Flora.output_ee_top_14d(
			lambda_rend, "./output/Earth2Flora_top_rend.txt", lambda_m_rend, lambda0_rend);
	}
}
