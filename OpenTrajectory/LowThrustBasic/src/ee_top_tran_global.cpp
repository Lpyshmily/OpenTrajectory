#include "LowThrustBasic.h"

#include "Constants.h"

int LowThrustBasic::solve_ee_top_tran_global(double* lambda)
{
	int flag = 0;

	double T0 = 0.01, T1 = 1E-4, Tmax = m_Tmax;

	m_Tmax = T0;
	double tof_guess = 10.0 * D2PI;
	flag = solve_ee_top_tran(tof_guess, lambda);
	if (!flag) return flag;

	flag = homotopy_Tmax_ee_top_tran(T0, T1, lambda);
	if (!flag) return flag;

	flag = search_optimal_Longitude_ee_top_fixed(lambda);

	flag = homotopy_Tmax_ee_top_tran(T1, Tmax, lambda);
	if (!flag) return flag;

	flag = search_optimal_Longitude_ee_top_fixed(lambda);

	return flag;
}
