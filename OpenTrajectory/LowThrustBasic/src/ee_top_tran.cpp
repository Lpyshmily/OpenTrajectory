#include "LowThrustBasic.h"

#include "basic_math.h"
#include "Homotopy.h"
#include "ODE45.h"
#include "random_threads.h"
#include "MinpackSolver.h"

#include "dyn.h"

/*
* 时间最优轨道转移问题的打靶函数
* 不考虑lambda0，lambdam和静态条件，6个协态初值共同满足归一化条件，变量个数为7
* 使用12维微分方程，不考虑质量协态；质量根据时间计算，不用积分
* x[7]：6个状态协态初值，猜测的末端时间
* fvec[7]：7个打靶方程的偏差量（待求量）包括5个末端状态、末端真经度协态、归一化条件
*/
int fvec_ee_top_tran(int n, const double* x, double* fvec, int iflag, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;

	double ees[6], eet[6];
	V_Copy(ees, pthis->m_ees, 6);
	V_Copy(eet, pthis->m_eet, 6);

	double t0 = pthis->m_t0;
	double tf = t0 + x[6];

	double xxs[12] = { ees[0], ees[1], ees[2], ees[3], ees[4], ees[5], x[0], x[1], x[2], x[3], x[4], x[5] };
	double xxt[12];
	integral_ode45(dyn_ee_top_12d, xxs, xxt, 12, t0, tf, pthis, pthis->m_ode45_top_abs_tol, pthis->m_ode45_top_rel_tol);

	fvec[0] = xxt[0] - eet[0];
	fvec[1] = xxt[1] - eet[1];
	fvec[2] = xxt[2] - eet[2];
	fvec[3] = xxt[3] - eet[3];
	fvec[4] = xxt[4] - eet[4];
	fvec[5] = xxt[11]; //末端真经度协态
	fvec[6] = V_Norm2(x, 6) - 1.0;

	return 1;
}

/*
* tf_guess：预计到达时间
* lambda[7]：6个协态初值、tf
*/
// Searches random initial costates for a minimum-time transfer solution.
int LowThrustBasic::solve_ee_top_tran(double tof_guess, double* lambda)
{
	int flag = 0; //求解成功则设置为1

	const int num_var = 7;
	double x[num_var], fx[num_var], xx[num_var - 2];
	int nmax = 5, nthis = 0;
	double tof_min = tof_guess;
	MSolver T1(num_var, 0);
	T1.setXtol(m_shoot_top_tol);

	//设置较高的次数，假定所有的转移问题都可以求解成功。
	for (int ii = 0; ii < 10000; ii++)
	{
		xx[0] = realRand(0.0, 0.5) * DPI;
		xx[1] = realRand(-0.5, 0.5) * DPI;
		xx[2] = realRand(-0.5, 0.5) * DPI;
		xx[3] = D2PI * realRand(0.0, 1.0);
		xx[4] = D2PI * realRand(0.0, 1.0);

		x[0] = sin(xx[0]) * sin(xx[1]);
		x[1] = sin(xx[0]) * cos(xx[1]) * sin(xx[3]);
		x[2] = sin(xx[0]) * cos(xx[1]) * cos(xx[3]);
		x[3] = cos(xx[0]) * sin(xx[2]);
		x[4] = cos(xx[0]) * cos(xx[2]) * sin(xx[4]);
		x[5] = cos(xx[0]) * cos(xx[2]) * cos(xx[4]);

		x[6] = realRand(0.0, 1.0) * tof_min; //随机猜测时间为初始到末尾，可精细调整

		int flag1 = T1.Solve(fvec_ee_top_tran, x, fx, this);
		if (flag1 > 0 && V_Norm2(fx, num_var) < 1.0E-5)
		{
			if (x[6] > 0.0) //求解成功nmax次，保证时间为正
			{
				nthis += 1;
				flag = 1;
				if (x[6] < tof_min)
				{
					tof_min = x[6];
					V_Copy(lambda, x, 7);
				}
				std::cout << "nthis: " << nthis << ", tof_min: " << tof_min * m_TUnit / Day2Second << " day." << std::endl;
				if (nthis >= nmax)
					break;
			}
		}
	}

	return flag;
}

/*
* 时间最优轨道转移问题的打靶函数
* 不考虑lambda0，lambdam和静态条件，6个协态初值共同满足归一化条件，变量个数为7
* 使用12维微分方程，不考虑质量协态；质量根据时间计算，不用积分
* x[7]：6个状态协态初值，猜测的末端时间
* fvec[7]：7个打靶方程的偏差量（待求量）包括5个末端状态、末端真经度协态、归一化条件
*/
int fvec_ee_top_tran_initial_guess(int n, const double* x, double* fvec, int iflag, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;

	double ees[6], eet[6];
	V_Copy(ees, pthis->m_ees, 6);
	V_Copy(eet, pthis->m_eet, 6);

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
	fvec[5] = xxt[11]; //末端真经度协态
	fvec[6] = V_Norm2(x, 6) - 1.0;

	return 1;
}

// Refines a supplied transfer solution, including its normalized flight time.
int LowThrustBasic::solve_ee_top_tran_initial_guess(double* lambda)
{
	int flag = 0; //求解成功则设置为1

	m_TofTop = lambda[6];

	const int num_var = 7;
	double x[num_var], fx[num_var];
	MSolver T1(num_var, 0);
	T1.setXtol(m_shoot_top_tol);

	V_Copy(x, lambda, 7);
	x[6] = 1.0;
	int flag1 = T1.Solve(fvec_ee_top_tran_initial_guess, x, fx, this);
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

// Continues a transfer solution from one maximum-thrust value to another.
int LowThrustBasic::homotopy_Tmax_ee_top_tran(double T_success, double T_target, double* lambda)
{
	double successfulTmax = T_success;
	double successfulLambda[7];
	V_Copy(successfulLambda, lambda, 7);

	return solve_homotopy(T_success, T_target, lambda,
		[this, &successfulTmax, &successfulLambda](double Tmax, double* currentLambda)
		{
			std::cout << "T_try: " << Tmax << std::endl;
			m_Tmax = Tmax;
			V_Copy(currentLambda, successfulLambda, 7);
			currentLambda[6] = successfulLambda[6] * successfulTmax / Tmax;

			const int flag = solve_ee_top_tran_initial_guess(currentLambda);
			if (flag)
			{
				std::cout << "tof: " << currentLambda[6] * m_TUnit / Day2Second << " day." << std::endl;
				print_array(currentLambda, 7, "lambda");
				successfulTmax = Tmax;
				V_Copy(successfulLambda, currentLambda, 7);
			}
			return flag;
		}, TOL_global, TOL_global);
}
