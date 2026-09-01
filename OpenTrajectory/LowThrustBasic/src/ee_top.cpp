#include "LowThrustBasic.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "basic_math.h"
#include "basic_orbit.h"
#include "ODE45.h"

#include "dyn.h"

// Propagates a time-optimal trajectory and returns its terminal multipliers.
void LowThrustBasic::result_ee_top_tran_rend(const double* lambda, double& Ls, double& lambda_m, double& lambda0)
{
	double xxs[14] = { m_ees[0], m_ees[1], m_ees[2], m_ees[3], m_ees[4], m_ees[5], m_m0,
					  lambda[0], lambda[1], lambda[2], lambda[3], lambda[4], lambda[5], 0.0 };
	double xxt[14];
	double tf = m_t0 + lambda[6];

	integral_ode45(dyn_ee_top_14d, xxs, xxt, 14, m_t0, tf, this, m_ode45_top_abs_tol, m_ode45_top_rel_tol);
	Ls = xxt[5];
	lambda_m = -xxt[13];
	xxt[13] = 0.0;
	lambda0 = get_lambda0_ee_top_14d_tran_rend_tf(tf, xxt, this);
}

// Writes one normalized time-optimal trajectory node to the output file.
void LowThrustBasic::output_ee_top_14d_core(double time, const double* xx, FILE* fid) const
{
	int conversionFlag = 0;
	double rv[6];
	ee2rv(conversionFlag, rv, xx, m_muNU);

	double switchingFunction = 0.0;
	double throttle = 0.0;
	double thrustDirection[3];
	x2alpha_ee_top_14d(xx, switchingFunction, throttle, thrustDirection, this);

	const double hamiltonian = ham_ee_top_14d(time, xx, this);
	fprintf(fid,
		"%.15e "
		"%.15e %.15e %.15e %.15e %.15e %.15e %.15e "
		"%.15e %.15e %.15e %.15e %.15e %.15e %.15e "
		"%.15e %.15e %.15e %.15e %.15e %.15e "
		"%.15e %.15e %.15e %.15e %.15e %.15e\n",
		time,
		xx[0], xx[1], xx[2], xx[3], xx[4], xx[5], xx[6],
		xx[7], xx[8], xx[9], xx[10], xx[11], xx[12], xx[13],
		rv[0], rv[1], rv[2], rv[3], rv[4], rv[5],
		hamiltonian, switchingFunction, throttle,
		thrustDirection[0], thrustDirection[1], thrustDirection[2]);
}

// Writes independently propagated nodes over the requested time interval.
void LowThrustBasic::output_ee_top_14d_interval(const double* xxs, double* xxt, const char* filename, double t0, double tf)
{
	FILE* fid = nullptr;
	if (fopen_s(&fid, filename, "w") != 0 || fid == nullptr)
	{
		std::cerr << "Failed to open trajectory output file: " << filename << std::endl;
		V_Copy(xxt, xxs, 14);
		return;
	}

	fprintf(fid,
		"time "
		"x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 "
		"rx ry rz vx vy vz "
		"hamiltonian switching_function throttle "
		"thrust_dir_r thrust_dir_t thrust_dir_n\n");

	output_ee_top_14d_core(t0, xxs, fid);
	V_Copy(xxt, xxs, 14);

	constexpr int timeNodeCountPerRevolution = 1000;
	double segmentStartTime = t0;
	while (segmentStartTime < tf)
	{
		int conversionFlag = 0;
		double orbitalElements[6];
		ee2coe(conversionFlag, orbitalElements, xxt, m_muNU);
		if (!conversionFlag)
		{
			break;
		}

		const double orbitalPeriod = D2PI * sqrt(
			orbitalElements[0] * orbitalElements[0] * orbitalElements[0] / m_muNU);
		const double segmentEndTime = std::min(segmentStartTime + orbitalPeriod, tf);
		const double segmentDuration = segmentEndTime - segmentStartTime;
		const int segmentNodeCount = std::max(1, static_cast<int>(std::ceil(
			timeNodeCountPerRevolution * segmentDuration / orbitalPeriod)));

		for (int nodeIndex = 1; nodeIndex <= segmentNodeCount; ++nodeIndex)
		{
			const double outputTime = segmentStartTime + segmentDuration * nodeIndex / segmentNodeCount;
			integral_ode45(dyn_ee_top_14d, xxs, xxt, 14, t0, outputTime, this,
				m_ode45_top_abs_tol, m_ode45_top_rel_tol);
			output_ee_top_14d_core(outputTime, xxt, fid);
		}

		if (segmentStartTime < tf)
		{
			segmentStartTime = segmentEndTime;
		}
	}

	fclose(fid);
}

// Normalizes the costates and writes the complete time-optimal trajectory.
void LowThrustBasic::output_ee_top_14d(const double* lambda, const char* filename, double lambdam, double lambda0)
{
	double xxs[14] = { m_ees[0], m_ees[1], m_ees[2], m_ees[3], m_ees[4], m_ees[5], m_m0,
		lambda[0], lambda[1], lambda[2], lambda[3], lambda[4], lambda[5], lambdam };
	for (int i = 0; i < 7; ++i)
	{
		xxs[i + 7] /= lambda0;
	}
	double xxt[14];
	output_ee_top_14d_interval(xxs, xxt, filename, m_t0, m_t0 + lambda[6]);
}
