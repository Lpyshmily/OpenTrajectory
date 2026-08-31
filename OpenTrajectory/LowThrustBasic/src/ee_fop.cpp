#include "LowThrustBasic.h"

#include <algorithm>
#include <cmath>
#include <cstdio>

#include "basic_math.h"
#include "basic_orbit.h"
#include "ODE45.h"

#include "dyn.h"

// Propagates the fuel-optimal trajectory and returns the terminal longitude.
void LowThrustBasic::result_ee_fop(double epsi, const double* lambda, double& Ls)
{
	m_epsi_fop = epsi;
	m_lambda0_fop = lambda[7];

	double xxs[14] = { m_ees[0], m_ees[1], m_ees[2], m_ees[3], m_ees[4], m_ees[5], m_m0,
					  lambda[0], lambda[1], lambda[2], lambda[3], lambda[4], lambda[5], lambda[6] };
	double xxt[14];

	integral_ode45(dyn_ee_fop_14d, xxs, xxt, 14, m_t0, m_tf, this, m_ode45_fop_abs_tol, m_ode45_fop_rel_tol);

	Ls = xxt[5];
}

// Writes one normalized fuel-optimal trajectory node to the output file.
void LowThrustBasic::output_ee_fop_14d_core(double time, const double* xx, FILE* fid) const
{
	int conversionFlag = 0;
	double rv[6];
	ee2rv(conversionFlag, rv, xx, m_muNU);
	if (!conversionFlag)
	{
		return;
	}

	double switchingFunction = 0.0;
	double throttle = 0.0;
	double thrustDirection[3];
	x2alpha_ee_fop_14d(xx, switchingFunction, throttle, thrustDirection, this);

	const double hamiltonian = ham_ee_fop_14d(time, xx, this);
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

// Writes about 1000 independently propagated nodes per orbital revolution.
void LowThrustBasic::output_ee_fop_14d(double epsi, const double* lambda, const char* filename)
{
	FILE* fid = nullptr;
	if (fopen_s(&fid, filename, "w") != 0 || fid == nullptr)
	{
		std::cerr << "Failed to open trajectory output file: " << filename << std::endl;
		return;
	}

	m_epsi_fop = epsi;
	m_lambda0_fop = lambda[7];

	fprintf(fid,
		"time "
		"x0 x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 "
		"rx ry rz vx vy vz "
		"hamiltonian switching_function throttle "
		"thrust_dir_r thrust_dir_t thrust_dir_n\n");

	const double initialState[14] =
	{
		m_ees[0], m_ees[1], m_ees[2], m_ees[3], m_ees[4], m_ees[5], m_m0,
		lambda[0], lambda[1], lambda[2], lambda[3], lambda[4], lambda[5], lambda[6]
	};

	output_ee_fop_14d_core(m_t0, initialState, fid);

	constexpr int timeNodeCountPerRevolution = 1000;
	double segmentStartTime = m_t0;
	double segmentStartState[14], outputState[14];;
	for (int i = 0; i < 14; ++i)
	{
		segmentStartState[i] = initialState[i];
	}

	bool integrationSucceeded = true;
	while (segmentStartTime < m_tf && integrationSucceeded)
	{
		int conversionFlag = 0;
		double orbitalElements[6];
		ee2coe(conversionFlag, orbitalElements, segmentStartState, m_muNU);

		double orbitalPeriod = D2PI * sqrt(orbitalElements[0] * orbitalElements[0] * orbitalElements[0] / m_muNU);

		double segmentEndTime = std::min(segmentStartTime + orbitalPeriod, m_tf);
		double segmentDuration = segmentEndTime - segmentStartTime;
		int segmentNodeCount = std::max(1, static_cast<int>(std::ceil(
			timeNodeCountPerRevolution * segmentDuration / orbitalPeriod)));

		for (int nodeIndex = 1; nodeIndex <= segmentNodeCount; ++nodeIndex)
		{
			double outputTime = segmentStartTime + segmentDuration * nodeIndex / segmentNodeCount;

			int integrationFlag = integral_ode45(
				dyn_ee_fop_14d, initialState, outputState, 14,
				m_t0, outputTime, this,
				m_ode45_fop_abs_tol, m_ode45_fop_rel_tol);

			output_ee_fop_14d_core(outputTime, outputState, fid);
			if (nodeIndex == segmentNodeCount)
			{
				for (int i = 0; i < 14; ++i)
				{
					segmentStartState[i] = outputState[i];
				}
			}
		}

		V_Copy(segmentStartState, outputState, 14);

		segmentStartTime = segmentEndTime;
	}

	fclose(fid);
}
