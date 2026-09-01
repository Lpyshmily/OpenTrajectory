#include "LowThrustBasicEx.h"

// Solves and outputs the global minimum-time GTO-to-GEO transfer example.
void test_GTO2GEO_top_tran_global()
{
	LowThrustBasic GTO2GEO;

	double InitialMass = 1500.0;
	double Isp = 2000.0;
	double Tmax = 1.0;
	double g0 = 9.80665;
	GTO2GEO.set_normalization_unit(GMofEarth, LUofEarth, InitialMass);
	GTO2GEO.set_parameters(InitialMass, Tmax, Isp, g0);
	double ees[6] = { 11623.0 * 1000.0 / GTO2GEO.m_LUnit, 0.75, 0.0, 0.0612, 0.0, DPI };
	double eet[6] = { 42165.0 * 1000.0 / GTO2GEO.m_LUnit, 0.00, 0.0, 0.0000, 0.0, 0.0 };
	GTO2GEO.set_ee(ees, eet);
	std::cout << "Tmax: " << GTO2GEO.m_Tmax << std::endl;

	int flag;
	double lambda[7];
	flag = GTO2GEO.solve_ee_top_tran_global(lambda);
	std::cout << "flag: " << flag << std::endl;
	if (flag)
	{
		double Ls, lambda_m, lambda0;
		GTO2GEO.result_ee_top_tran_rend(lambda, Ls, lambda_m, lambda0);
		GTO2GEO.output_ee_top_14d(
			lambda, "./output/GTO2GEO_top_tran_global.txt", lambda_m, lambda0);
	}
}
