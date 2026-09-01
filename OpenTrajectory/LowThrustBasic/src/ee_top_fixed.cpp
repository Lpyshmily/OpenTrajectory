#include "LowThrustBasic.h"

#include "basic_math.h"
#include "Homotopy.h"
#include "ODE45.h"
#include "MinpackSolver.h"

#include "dyn.h"

/*
* 时间最优定点问题的打靶函数
* 不考虑lambda0，lambdam和静态条件，6个协态初值共同满足归一化条件，变量个数为7
* 使用12维微分方程，不考虑质量协态；质量根据时间计算，不用积分
* x[7]：6个状态协态初值，猜测的末端时间
* fvec[7]：7个打靶方程的偏差量（待求量）包括6个末端状态、归一化条件
*/
int fvec_ee_top_fixed_initial_guess(int n, const double* x, double* fvec, int iflag, const void* para)
{
    LowThrustBasic* pthis = (LowThrustBasic*)para;

	double ees[6], eet[6];
	V_Copy(ees, pthis->m_ees, 6);
	V_Copy(eet, pthis->m_eet, 6);
	eet[5] = pthis->m_LongitudeTopFixed;

	double t0 = pthis->m_t0;
	double tf = t0 + x[6] * pthis->m_TofTop;

    double xxs[12] = { ees[0], ees[1], ees[2], ees[3], ees[4], ees[5], x[0], x[1], x[2], x[3], x[4], x[5] };
    double xxt[12];
    integral_ode45(dyn_ee_top_12d, xxs, xxt, 12, t0, tf, pthis, pthis->m_ode45_top_abs_tol, pthis->m_ode45_top_rel_tol);

    fvec[0] = xxt[0] - eet[0];
    fvec[1] = xxt[1] - eet[1];
    fvec[2] = xxt[2] - eet[2];
    fvec[3] = xxt[3] - eet[3];
    fvec[4] = xxt[4] - eet[4];
    fvec[5] = xxt[5] - eet[5];
    fvec[6] = V_Norm2(x, 6) - 1.0;

    return 1;
}

// Refines a supplied minimum-time solution to a fixed terminal longitude.
int LowThrustBasic::solve_ee_top_fixed_initial_guess(double* lambda)
{
    int flag = 0; //求解成功则设置为1

    m_TofTop = lambda[6];

    const int num_var = 7;
    double x[num_var], fx[num_var];
    MSolver T1(num_var, 0);
	T1.setXtol(m_shoot_top_tol);

    V_Copy(x, lambda, 7);
    x[6] = 1.0;
    int flag1 = T1.Solve(fvec_ee_top_fixed_initial_guess, x, fx, this);
    //std::cout << "Shoot flag: " << flag1 << std::endl;
    if (flag1 > 0 && V_Norm2(fx, num_var) < 1.0e-8)
    {
        printf("norm_fvec: %e\n", V_Norm2(fx, num_var));
        flag = 1;
        V_Copy(lambda, x, 7);
        lambda[6] = x[6] * m_TofTop;
    }
    return flag;
}

// Continues a fixed-point solution between terminal longitudes.
int LowThrustBasic::homotopy_Longitude_ee_top_fixed(double L_success, double L_target, double* lambda)
{
	return solve_homotopy(L_success, L_target, lambda,
		[this](double longitude, double* currentLambda)
		{
			std::cout << "L_try: " << longitude << std::endl;
			m_LongitudeTopFixed = longitude;
			const int flag = solve_ee_top_fixed_initial_guess(currentLambda);
			if (flag)
			{
				std::cout << "tof: " << currentLambda[6] * m_TUnit / Day2Second << " day." << std::endl;
				print_array(currentLambda, 7, "lambda");
			}
			return flag;
		}, TOL_global, 1.0e-3);
}

// Converts a fixed-point solution into a transfer candidate and keeps improvements.
int LowThrustBasic::ee_top_fixed_to_better_tran(const double* lambda, double& tbest, double* lambda_best, double& Lbest)
{
	int flag = 0;

	double lambda_tran[7];
	V_Copy(lambda_tran, lambda, 7);
	flag = solve_ee_top_tran_initial_guess(lambda_tran);
	std::cout << "Fixed-tran: flag: " << flag << std::endl;
	if (flag == 1)
	{
		print_array(lambda_tran, 7, "lambda_tran");
		double temp_lambda_m, temp_lambda0, temp_Ls;
		result_ee_top_tran_rend(lambda_tran, temp_Ls, temp_lambda_m, temp_lambda0);
		std::cout << "Fixed-tran: Ls: " << temp_Ls << ", tf: " << lambda_tran[6] * m_TUnit / Day2Second << " day, ";
		std::cout << "lambda_m: " << temp_lambda_m << ", lambda0: " << temp_lambda0 << std::endl;
		if (lambda_tran[6] < tbest)
		{
			tbest = lambda_tran[6];
			V_Copy(lambda_best, lambda_tran, 7);
			Lbest = temp_Ls;
			std::cout << "Fixed-tran: Lbest: " << Lbest << ", tbest: " << tbest * m_TUnit / Day2Second << " day." << std::endl;
		}
	}

	return flag;
}

// Searches neighboring terminal longitudes for a better transfer solution.
int LowThrustBasic::search_optimal_Longitude_ee_top_fixed(double* lambda)
{
	int flag = 0;

	double lambda_m, lambda0, Ls;
	result_ee_top_tran_rend(lambda, Ls, lambda_m, lambda0);
	std::cout << "lambda_m: " << lambda_m << ", lambda0: " << lambda0 << std::endl;
	std::cout << "Ls: " << Ls << std::endl;
	std::cout << std::endl;

	// 求解当前的时间最优定点问题
	double lambda_success[7];
	m_LongitudeTopFixed = Ls;
	V_Copy(lambda_success, lambda, 7);
	flag = solve_ee_top_fixed_initial_guess(lambda_success);
	std::cout << "flag: " << flag << std::endl;
	if (!flag) return flag;
	print_array(lambda_success, 7, "lambda");
	std::cout << "tof: " << lambda_success[6] * m_TUnit / Day2Second << " day." << std::endl;
	// 记录当前解
	double tbest = lambda_success[6];
	double Lbest = Ls;
	double lambda_best[7];
	V_Copy(lambda_best, lambda_success, 7);
	V_Copy(lambda, lambda_success, 7);

	// 用当前解求解时间最优轨道转移问题
	flag = ee_top_fixed_to_better_tran(lambda, tbest, lambda_best, Lbest);

	//在当前结果的基础上寻找全局最优解
	double step = 0.5, range = 4 * DPI; //这两个参数非常重要
	//向前
	m_LongitudeTopFixed = Ls;
	V_Copy(lambda, lambda_success, 7);
	while (m_LongitudeTopFixed < Lbest + range)
	{
		std::cout << std::endl << m_LongitudeTopFixed + step << ", ";
		flag = homotopy_Longitude_ee_top_fixed(m_LongitudeTopFixed, m_LongitudeTopFixed + step, lambda);
		m_LongitudeTopFixed += step;
		if (!flag) break;
		print_array(lambda, 7, "lambda");
		std::cout << "tof: " << lambda[6] * m_TUnit / Day2Second << " day." << std::endl;
		if (lambda[6] < tbest)
		{
			tbest = lambda[6];
			Lbest = m_LongitudeTopFixed;
			V_Copy(lambda_best, lambda, 7);
			std::cout << "Lbest: " << Lbest << ", tbest: " << tbest * m_TUnit / Day2Second << " day." << std::endl;
		}

		flag = ee_top_fixed_to_better_tran(lambda, tbest, lambda_best, Lbest);
	}
	//向后
	m_LongitudeTopFixed = Ls;
	V_Copy(lambda, lambda_success, 7);
	while (m_LongitudeTopFixed > Lbest - range)
	{
		std::cout << std::endl << m_LongitudeTopFixed - step << ", ";
		flag = homotopy_Longitude_ee_top_fixed(m_LongitudeTopFixed, m_LongitudeTopFixed - step, lambda);
		m_LongitudeTopFixed -= step;
		if (!flag) break;
		print_array(lambda, 7, "lambda");
		std::cout << "tof: " << lambda[6] * m_TUnit / Day2Second << " day." << std::endl;
		if (lambda[6] < tbest)
		{
			tbest = lambda[6];
			Lbest = m_LongitudeTopFixed;
			V_Copy(lambda_best, lambda, 7);
			std::cout << "Lbest: " << Lbest << ", tbest: " << tbest * m_TUnit / Day2Second << " day." << std::endl;
		}

		flag = ee_top_fixed_to_better_tran(lambda, tbest, lambda_best, Lbest);
	}

	flag = 1;

	std::cout << std::endl << "The global optimal solution is:" << std::endl;
	print_array(lambda_best, 7, "lambda");
	std::cout << "tf: " << lambda_best[6] * m_TUnit / Day2Second << " day." << std::endl;
	std::cout << "Lbest: " << Lbest << std::endl;

	result_ee_top_tran_rend(lambda_best, Ls, lambda_m, lambda0);
	std::cout << "lambda_m: " << lambda_m << ", lambda0: " << lambda0 << std::endl;
	std::cout << "Ls: " << Ls << std::endl;
	std::cout << std::endl;

	V_Copy(lambda, lambda_best, 7);

	return flag;
}
