#include "LowThrustBasicEx.h"

void test_Earth2Venus_fop()
{
	double Tmax = 0.33;
	double InitialMass = 1500.0;
	double Isp = 3800.0;
	double g0 = 9.80665;

	LowThrustBasic Earth2Venus;
	Earth2Venus.set_normalization_unit(GMofSun, AU, InitialMass);
	Earth2Venus.set_parameters(InitialMass, Tmax, Isp, g0);
	Earth2Venus.m_t0 = 0.0;
	Earth2Venus.m_tf = 1000.0 * Day2Second / Earth2Venus.m_TUnit;

	//归一化单位
	double rvs_original[6] = { 9.708322E-1, 2.375844E-1, -1.671055E-6, -1.598191, 6.081958, 9.443368E-5 };
	double rvt_original[6] = { -3.277178E-1, 6.389172E-1, 2.765929E-2, -6.598211, -3.412933, 3.340902E-1 };
	//转化为归一化单位的春分点轨道根数
	double rvs[6], rvt[6];
	V_Copy(rvs, rvs_original, 6);
	V_Copy(rvt, rvt_original, 6);
	for (int i = 3; i < 6; ++i)
	{
		rvs[i] *= Earth2Venus.m_TUnit / 365.25 / Day2Second;
		rvt[i] *= Earth2Venus.m_TUnit / 365.25 / Day2Second;
	}
	Earth2Venus.set_ee_by_rv(rvs, rvt, 3);

	std::cout << "\n========== Earth -> Venus / Fuel Optimal ==========" << std::endl;
	double epsi_start = 1.0, epsi_target = 0.0;

	std::cout << "\n[Transfer]" << std::endl;
	double lambda_tran[8], mf_tran;
	int flag_tran = Earth2Venus.solve_ee_fop_tran(epsi_start, lambda_tran, mf_tran);
	std::cout << "transfer status: " << flag_tran << std::endl;
	if (!flag_tran) return;
	std::cout << "transfer initial mass: " << mf_tran * Earth2Venus.m_MUnit << " kg." << std::endl;
	flag_tran = Earth2Venus.homotopy_ee_fop_tran(epsi_start, epsi_target, lambda_tran, mf_tran);
	std::cout << "transfer homotopy status: " << flag_tran << std::endl;
	//if (!flag_tran) return;
	//Earth2Venus.output_ee_fop_14d(epsi_target, lambda_tran, "../output/Earth2Venus_fop_tran.txt");

	std::cout << "\n[Best Transfer Search]" << std::endl;
	double lambda_tran_best[8], mf_tran_best;
	int flag_tran_best = Earth2Venus.solve_ee_fop_tran_best(epsi_start, epsi_target, lambda_tran_best, mf_tran_best);
	//Earth2Venus.output_ee_fop_14d(epsi_target, lambda_tran_best, "../output/Earth2Venus_fop_tran_best.txt");

	std::cout << "\n[Rendezvous]" << std::endl;
	double lambda_rend[8], mf_rend;
	int flag_rend = Earth2Venus.solve_ee_fop_rend(epsi_start, lambda_rend, mf_rend);
	std::cout << "rendezvous status: " << flag_rend << std::endl;
	if (!flag_rend) return;
	std::cout << "rendezvous initial mass: " << mf_rend * Earth2Venus.m_MUnit << " kg." << std::endl;
	flag_rend = Earth2Venus.homotopy_ee_fop_rend(epsi_start, epsi_target, lambda_rend, mf_rend);
	std::cout << "rendezvous homotopy status: " << flag_rend << std::endl;
	//if (!flag_rend) return;
	//Earth2Venus.output_ee_fop_14d(epsi_target, lambda_rend, "../output/Earth2Venus_fop_rend.txt");
}
