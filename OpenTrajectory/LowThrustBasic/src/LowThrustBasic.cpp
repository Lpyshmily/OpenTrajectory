#include "LowThrustBasic.h"

#include <iostream>
#include <iomanip>

#include "basic_math.h"
#include "basic_orbit.h"

FopHomoType LowThrustBasic::fop_homo_flag = QS;

LowThrustBasic::LowThrustBasic() : m_muNU(1.0), m_t0(0.0),
m_ode45_top_abs_tol(1E-12), m_ode45_top_rel_tol(1E-10), m_shoot_top_tol(1E-10),
m_ode45_fop_abs_tol(1E-12), m_ode45_fop_rel_tol(1E-10), m_shoot_fop_tol(1E-10),
TOL_global(1E-10), m_TofTop(0.0), m_RoundsTopRend(0), m_DthetaTopRend(0.0),
m_LongitudeTopFixed(0.0)
{
	//
}

void LowThrustBasic::set_normalization_unit(double mu, double LU, double mass)
{
	m_mu = mu;
	m_LUnit = LU;
	m_TUnit = sqrt(m_LUnit * m_LUnit * m_LUnit / m_mu);
	m_VUnit = m_LUnit / m_TUnit;
	m_AUnit = m_VUnit / m_TUnit;
	m_MUnit = mass;
	std::cout << std::scientific << std::setprecision(15);
	std::cout << "m_mu: " << m_mu << std::endl;
	std::cout << "m_LUnit: " << m_LUnit << std::endl;
	std::cout << "m_TUnit: " << m_TUnit << std::endl;
	std::cout << "m_VUnit: " << m_VUnit << std::endl;
	std::cout << "m_AUnit: " << m_AUnit << std::endl;
	std::cout << "m_MUnit: " << m_MUnit << std::endl;
	std::cout << std::fixed << std::setprecision(6);
}

void LowThrustBasic::set_parameters(double m0, double Tmax, double Isp, double g0)
{
	m_m0 = m0 / m_MUnit;
	m_Tmax = Tmax / m_MUnit / m_AUnit;
	m_Isp = Isp / m_TUnit;
	m_g0 = g0 / m_AUnit;
}

void LowThrustBasic::set_ee(const double* ees, const double* eet)
{
	V_Copy(m_ees, ees, 6);
	V_Copy(m_eet, eet, 6);
}

void LowThrustBasic::set_ee_by_rv(const double* rvs, const double* rvt, int Nrev)
{
	int temp_flag;
	rv2ee(temp_flag, m_ees, rvs, m_muNU);
	rv2ee(temp_flag, m_eet, rvt, m_muNU);
	m_eet[5] += Nrev * D2PI;
	print_array(m_ees, 6, "ees");
	print_array(m_eet, 6, "eet");
}

void LowThrustBasic::set_ee_by_coe(const double* coes, const double* coet, int Nrev)
{
	int temp_flag;
	coe2ee(temp_flag, m_ees, coes, m_muNU);
	coe2ee(temp_flag, m_eet, coet, m_muNU);
	m_eet[5] += Nrev * D2PI;
	print_array(m_ees, 6, "ees");
	print_array(m_eet, 6, "eet");
}
