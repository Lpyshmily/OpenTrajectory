#include "LowThrustBasic.h"

#include "basic_math.h"
#include "Homotopy.h"
#include "ODE45.h"
#include "random_threads.h"
#include "MinpackSolver.h"

#include "dyn.h"

/*
* 燃料最优、积分型性能指标、ICN、轨道转移
* x[8]：7个协态初值，归一化乘子
* fvec[8]：5个末端状态，末端真经度协态，末端质量协态，归一化条件
*/
int fvec_ee_fop_tran(int n, const double* x, double* fvec, int iflag, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;

	double ees[6], eet[6];
	V_Copy(ees, pthis->m_ees, 6);
	V_Copy(eet, pthis->m_eet, 6);

	pthis->m_lambda0_fop = x[7];

	double xxs[14] = { ees[0], ees[1], ees[2], ees[3], ees[4], ees[5], pthis->m_m0, x[0], x[1], x[2], x[3], x[4], x[5], x[6] };
	double xxt[14];
	integral_ode45(dyn_ee_fop_14d, xxs, xxt, 14, pthis->m_t0, pthis->m_tf, pthis, pthis->m_ode45_fop_abs_tol, pthis->m_ode45_fop_rel_tol);

	fvec[0] = xxt[0] - eet[0];
	fvec[1] = xxt[1] - eet[1];
	fvec[2] = xxt[2] - eet[2];
	fvec[3] = xxt[3] - eet[3];
	fvec[4] = xxt[4] - eet[4];
	fvec[5] = xxt[12];
	fvec[6] = xxt[13];
	fvec[7] = V_Norm2(x, 8) - 1.0;

	return 1;
}

/*
* flag_homo：同伦形式
* epsi：燃料最优同伦参数
* lambda[8]：7个协态初值，归一化乘子
*/
int LowThrustBasic::solve_ee_fop_tran(double epsi, double* lambda, double& mf)
{
	int flag = 0; //求解成功则设置为1

	m_epsi_fop = epsi;

	const int num_var = 8;
	double x[num_var], fx[num_var], xx[num_var - 1];
	MSolver T1(num_var, 0);
	T1.setXtol(m_shoot_fop_tol);

	for (int ii = 0; ii < 10000; ii++)
	{
		xx[0] = realRand(0.0, 0.5) * DPI;
		xx[1] = realRand(0.0, 0.5) * DPI;
		xx[2] = realRand(0.0, 0.5) * DPI;
		xx[3] = realRand(-0.5, 0.5) * DPI;
		xx[4] = realRand(-0.5, 0.5) * DPI;
		xx[5] = D2PI * realRand(0.0, 1.0);
		xx[6] = D2PI * realRand(0.0, 1.0);

		x[0] = cos(xx[0]) * cos(xx[1]) * cos(xx[2]) * cos(xx[3]) * cos(xx[5]);
		x[1] = cos(xx[0]) * cos(xx[1]) * cos(xx[2]) * cos(xx[3]) * sin(xx[5]);
		x[2] = cos(xx[0]) * cos(xx[1]) * cos(xx[2]) * sin(xx[3]);
		x[3] = cos(xx[0]) * cos(xx[1]) * sin(xx[2]) * cos(xx[4]) * cos(xx[6]);
		x[4] = cos(xx[0]) * cos(xx[1]) * sin(xx[2]) * cos(xx[4]) * sin(xx[6]);
		x[5] = cos(xx[0]) * cos(xx[1]) * sin(xx[2]) * sin(xx[4]);
		x[6] = cos(xx[0]) * sin(xx[1]); //质量协态初值一定为正
		x[7] = sin(xx[0]); //归一化乘子为正

		int flag1 = T1.Solve(fvec_ee_fop_tran, x, fx, this);
		if (flag1 > 0 && x[7] > 0.0 && V_Norm2(fx, num_var) < 1.0e-5)
		{
			double xxs[14] = { m_ees[0], m_ees[1], m_ees[2], m_ees[3], m_ees[4], m_ees[5], m_m0,
							   x[0], x[1], x[2], x[3], x[4], x[5], x[6] };
			double xxt[14];
			m_lambda0_fop = x[7];
			int temp_flag = integral_ode45(dyn_ee_fop_14d, xxs, xxt, 14,
				m_t0, m_tf, this, m_ode45_fop_abs_tol, m_ode45_fop_rel_tol);

			//std::cout << "lambda_0: " << x[7] << std::endl;
			flag = 1;
			mf = xxt[6];
			V_Copy(lambda, x, num_var);

			break;
		}
	}

	return flag;
}

int LowThrustBasic::solve_ee_fop_tran_initial_guess(double epsi, double* lambda, double& mf)
{
	int flag = 0; //求解成功则设置为1

	m_epsi_fop = epsi;

	const int num_var = 8;
	double x[num_var], fx[num_var];
	MSolver T1(num_var, 0);
	T1.setXtol(m_shoot_fop_tol);

	V_Copy(x, lambda, num_var);
	int flag1 = T1.Solve(fvec_ee_fop_tran, x, fx, this);
	if (flag1 > 0 && x[7] > 0.0 && V_Norm2(fx, num_var) < 1.0e-5)
	{
		double xxs[14] = { m_ees[0], m_ees[1], m_ees[2], m_ees[3], m_ees[4], m_ees[5], m_m0,
							   x[0], x[1], x[2], x[3], x[4], x[5], x[6] };
		double xxt[14];
		m_lambda0_fop = x[7];
		integral_ode45(dyn_ee_fop_14d, xxs, xxt, 14,
			m_t0, m_tf, this, m_ode45_fop_abs_tol, m_ode45_fop_rel_tol);

		//std::cout << "lambda_0: " << x[7] << std::endl;
		flag = 1;
		mf = xxt[6];
		V_Copy(lambda, x, num_var);
	}

	return flag;
}

//同伦参数从大到小
int LowThrustBasic::homotopy_ee_fop_tran(double epsi_success, double epsi_target, double* lambda, double& mf)
{
	int flag = 0;
	//变步长同伦
	double epsi_try, depsi;
	do
	{
		depsi = epsi_target - epsi_success;
		while (true)
		{
			epsi_try = epsi_success + depsi;
			std::cout << "epsi_try: " << epsi_try << std::endl;
			flag = solve_ee_fop_tran_initial_guess(epsi_try, lambda, mf);
			if (flag)
			{
				std::cout << "mf: " << mf * m_MUnit << " kg." << std::endl;
				print_array(lambda, 8, "lambda");
				epsi_success = epsi_try;
				break;
			}
			else
			{
				depsi *= 0.5;
				if (fabs(depsi) < 1E-5)
				{
					flag = 0;
					break;
				}
			}
		}
		if (!flag)
		{
			break;
		}
	} while (fabs(epsi_target - epsi_success) > 1E-5);
	return flag;
}

// 多次重复计算，寻找epsi_target对应的最优解
int LowThrustBasic::solve_ee_fop_tran_best(double epsi_start, double epsi_target, double* lambda_best, double& mf_best, int nmax)
{
	int flag = 0;

	int nthis = 0;

	mf_best = 0.0;

	int flag_temp;
	double lambda_temp[8], mf_temp;

	while (true)
	{
		flag_temp = solve_ee_fop_tran(epsi_start, lambda_temp, mf_temp);
		if (!flag_temp) break;
		flag_temp = homotopy_ee_fop_tran(epsi_start, epsi_target, lambda_temp, mf_temp);
		if (!flag_temp) break;

		if (mf_temp > mf_best)
		{
			mf_best = mf_temp;
			V_Copy(lambda_best, lambda_temp, 8);
		}
		flag = 1;
		nthis += 1;
		std::cout << "nthis: " << nthis << ", mf_best: " << mf_best * m_MUnit << " kg." << std::endl;
		if (nthis >= nmax) break;

	}

	return flag;
}
