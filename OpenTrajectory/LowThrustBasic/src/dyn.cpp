#include "dyn.h"

#include <cmath>

#include "LowThrustBasic.h"

////////////////////时间最优////////////////////

// 12维动力学方程 不包含质量和质量协态
int dyn_ee_top_12d(double t, const double* x, double* dx, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;
	double Gms = pthis->m_muNU, Tmax = pthis->m_Tmax, Isp = pthis->m_Isp, gg0 = pthis->m_g0, m0 = pthis->m_m0;

	double cl = cos(x[5]);
	double sl = sin(x[5]);
	double w = 1.0 + x[1] * cl + x[2] * sl;
	double s2 = 1.0 + x[3] * x[3] + x[4] * x[4];
	double aa = sqrt(x[0] / Gms);
	double aaw = aa / w;
	double s3c4 = x[3] * sl - x[4] * cl;
	double M12 = aaw * 2.0 * x[0];
	double M21 = aa * sl;
	double M22 = aaw * ((1.0 + w) * cl + x[1]);
	double M31 = -aa * cl;
	double M32 = aaw * ((1.0 + w) * sl + x[2]);
	double M43 = aaw * s2 * cl / 2.0;
	double M53 = aaw * s2 * sl / 2.0;
	double M63 = aaw * s3c4;
	double M33 = M63 * x[1];
	double M23 = -M63 * x[2];
	double D6 = sqrt(Gms * x[0]) * w * w / x[0] / x[0];
	double lamM[3];

	lamM[0] = -x[7] * M21 - x[8] * M31;
	lamM[1] = -x[6] * M12 - x[7] * M22 - x[8] * M32;
	lamM[2] = -x[7] * M23 - x[8] * M33 - x[9] * M43 - x[10] * M53 - x[11] * M63;
	double lamM2 = sqrt(lamM[0] * lamM[0] + lamM[1] * lamM[1] + lamM[2] * lamM[2]);

	double u = 1.0; //时间最优问题中始终满推
	double m = m0 - Tmax / Isp / gg0 * t;

	double t1 = Tmax * u / m / lamM2;
	dx[0] = t1 * M12 * lamM[1];
	dx[1] = t1 * (M21 * lamM[0] + M22 * lamM[1] + M23 * lamM[2]);
	dx[2] = t1 * (M31 * lamM[0] + M32 * lamM[1] + M33 * lamM[2]);
	dx[3] = t1 * M43 * lamM[2];
	dx[4] = t1 * M53 * lamM[2];
	dx[5] = t1 * M63 * lamM[2] + D6;

	double M1112 = 1.5 * M12 / x[0];
	double M1121 = 0.5 * M21 / x[0];
	double M1122 = 0.5 * M22 / x[0];
	double M1123 = 0.5 * M23 / x[0];
	double M1131 = 0.5 * M31 / x[0];
	double M1132 = 0.5 * M32 / x[0];
	double M1133 = 0.5 * M33 / x[0];
	double M1143 = 0.5 * M43 / x[0];
	double M1153 = 0.5 * M53 / x[0];
	double M1163 = 0.5 * M63 / x[0];

	double s1c2 = -x[1] * sl + x[2] * cl;
	double slw = sl / w;
	double clw = cl / w;
	double s1c2w = s1c2 / w;
	double c3s4 = x[3] * cos(x[5]) + x[4] * sin(x[5]);

	double D11 = -1.5 * D6 / x[0];
	double D12 = D6 * 2.0 * clw;
	double D13 = D6 * 2.0 * slw;
	double D16 = D6 * 2.0 * s1c2w;

	double M1212 = -M12 * clw;
	double M1312 = -M12 * slw;
	double M1612 = -M12 * s1c2w;

	double M1621 = aa * cl;
	double M1631 = aa * sl;

	double M1222 = -M22 * clw + aaw * (cl * cl + 1.0);
	double M1322 = -M22 * slw + aaw * sl * cl;
	double M1622 = -M22 * s1c2w + aaw * (s1c2 * cl - (1.0 + w) * sl);

	double M1232 = -M32 * clw + aaw * sl * cl;
	double M1332 = -M32 * slw + aaw * (sl * sl + 1.0);
	double M1632 = -M32 * s1c2w + aaw * ((1.0 + w) * cl + s1c2 * sl);

	double M1263 = -M63 * clw;
	double M1363 = -M63 * slw;
	double M1463 = aaw * sl;
	double M1563 = -aaw * cl;
	double M1663 = -M63 * s1c2w + aaw * c3s4;

	double M1223 = -M23 * clw;
	double M1323 = -M23 * slw - M63;
	double M1423 = -aaw * sl * x[2];
	double M1523 = aaw * cl * x[2];
	double M1623 = -M23 * s1c2w - aaw * c3s4 * x[2];

	double M1233 = -M33 * clw + M63;
	double M1333 = -M33 * slw;
	double M1433 = aaw * sl * x[1];
	double M1533 = -aaw * cl * x[1];
	double M1633 = -M33 * s1c2w + aaw * c3s4 * x[1];

	double M1243 = -M43 * clw;
	double M1343 = -M43 * slw;
	double M1443 = aaw * cl * x[3];
	double M1543 = aaw * cl * x[4];
	double M1643 = -M43 * s1c2w - M53;

	double M1253 = -M53 * clw;
	double M1353 = -M53 * slw;
	double M1453 = aaw * sl * x[3];
	double M1553 = aaw * sl * x[4];
	double M1653 = -M53 * s1c2w + M43;

	dx[6] = -t1 * (lamM[0] * (x[7] * M1121 + x[8] * M1131) + lamM[1] * (x[6] * M1112 + x[7] * M1122 + x[8] * M1132)
		+ lamM[2] * (x[7] * M1123 + x[8] * M1133 + x[9] * M1143 + x[10] * M1153 + x[11] * M1163)) - x[11] * D11;
	dx[7] = -t1 * (lamM[1] * (x[6] * M1212 + x[7] * M1222 + x[8] * M1232) + lamM[2] * (x[7] * M1223 + x[8] * M1233 +
		x[9] * M1243 + x[10] * M1253 + x[11] * M1263)) - x[11] * D12;
	dx[8] = -t1 * (lamM[1] * (x[6] * M1312 + x[7] * M1322 + x[8] * M1332) + lamM[2] * (x[7] * M1323 + x[8] * M1333 +
		x[9] * M1343 + x[10] * M1353 + x[11] * M1363)) - x[11] * D13;
	dx[9] = -t1 * lamM[2] * (x[7] * M1423 + x[8] * M1433 + x[9] * M1443 + x[10] * M1453 + x[11] * M1463);
	dx[10] = -t1 * lamM[2] * (x[7] * M1523 + x[8] * M1533 + x[9] * M1543 + x[10] * M1553 + x[11] * M1563);
	dx[11] = -t1 * (lamM[0] * (x[7] * M1621 + x[8] * M1631) + lamM[1] * (x[6] * M1612 + x[7] * M1622 + x[8] * M1632)
		+ lamM[2] * (x[7] * M1623 + x[8] * M1633 + x[9] * M1643 + x[10] * M1653 + x[11] * M1663)) - x[11] * D16;

	return 1;
}

// 14维动力学方程 包含质量和质量协态
int dyn_ee_top_14d(double t, const double* x, double* dx, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;
	double Gms = pthis->m_muNU, Tmax = pthis->m_Tmax, Isp = pthis->m_Isp, gg0 = pthis->m_g0;

	double cl = cos(x[5]);
	double sl = sin(x[5]);
	double w = 1.0 + x[1] * cl + x[2] * sl;
	double s2 = 1.0 + x[3] * x[3] + x[4] * x[4];
	double aa = sqrt(x[0] / Gms);
	double aaw = aa / w;
	double s3c4 = x[3] * sl - x[4] * cl;
	double M12 = aaw * 2.0 * x[0];
	double M21 = aa * sl;
	double M22 = aaw * ((1.0 + w) * cl + x[1]);
	double M31 = -aa * cl;
	double M32 = aaw * ((1.0 + w) * sl + x[2]);
	double M43 = aaw * s2 * cl / 2.0;
	double M53 = aaw * s2 * sl / 2.0;
	double M63 = aaw * s3c4;
	double M33 = M63 * x[1];
	double M23 = -M63 * x[2];
	double D6 = sqrt(Gms * x[0]) * w * w / x[0] / x[0];
	double lamM[3];

	lamM[0] = -x[8] * M21 - x[9] * M31;
	lamM[1] = -x[7] * M12 - x[8] * M22 - x[9] * M32;
	lamM[2] = -x[8] * M23 - x[9] * M33 - x[10] * M43 - x[11] * M53 - x[12] * M63;
	double lamM2 = sqrt(lamM[0] * lamM[0] + lamM[1] * lamM[1] + lamM[2] * lamM[2]);

	double u = 1.0; //时间最优问题中始终满推

	double t1 = Tmax * u / x[6] / lamM2;
	dx[0] = t1 * M12 * lamM[1];
	dx[1] = t1 * (M21 * lamM[0] + M22 * lamM[1] + M23 * lamM[2]);
	dx[2] = t1 * (M31 * lamM[0] + M32 * lamM[1] + M33 * lamM[2]);
	dx[3] = t1 * M43 * lamM[2];
	dx[4] = t1 * M53 * lamM[2];
	dx[5] = t1 * M63 * lamM[2] + D6;
	dx[6] = -Tmax * u / Isp / gg0;

	double M1112 = 1.5 * M12 / x[0];
	double M1121 = 0.5 * M21 / x[0];
	double M1122 = 0.5 * M22 / x[0];
	double M1123 = 0.5 * M23 / x[0];
	double M1131 = 0.5 * M31 / x[0];
	double M1132 = 0.5 * M32 / x[0];
	double M1133 = 0.5 * M33 / x[0];
	double M1143 = 0.5 * M43 / x[0];
	double M1153 = 0.5 * M53 / x[0];
	double M1163 = 0.5 * M63 / x[0];

	double s1c2 = -x[1] * sl + x[2] * cl;
	double slw = sl / w;
	double clw = cl / w;
	double s1c2w = s1c2 / w;
	double c3s4 = x[3] * cos(x[5]) + x[4] * sin(x[5]);

	double D11 = -1.5 * D6 / x[0];
	double D12 = D6 * 2.0 * clw;
	double D13 = D6 * 2.0 * slw;
	double D16 = D6 * 2.0 * s1c2w;

	double M1212 = -M12 * clw;
	double M1312 = -M12 * slw;
	double M1612 = -M12 * s1c2w;

	double M1621 = aa * cl;
	double M1631 = aa * sl;

	double M1222 = -M22 * clw + aaw * (cl * cl + 1.0);
	double M1322 = -M22 * slw + aaw * sl * cl;
	double M1622 = -M22 * s1c2w + aaw * (s1c2 * cl - (1.0 + w) * sl);

	double M1232 = -M32 * clw + aaw * sl * cl;
	double M1332 = -M32 * slw + aaw * (sl * sl + 1.0);
	double M1632 = -M32 * s1c2w + aaw * ((1.0 + w) * cl + s1c2 * sl);

	double M1263 = -M63 * clw;
	double M1363 = -M63 * slw;
	double M1463 = aaw * sl;
	double M1563 = -aaw * cl;
	double M1663 = -M63 * s1c2w + aaw * c3s4;

	double M1223 = -M23 * clw;
	double M1323 = -M23 * slw - M63;
	double M1423 = -aaw * sl * x[2];
	double M1523 = aaw * cl * x[2];
	double M1623 = -M23 * s1c2w - aaw * c3s4 * x[2];

	double M1233 = -M33 * clw + M63;
	double M1333 = -M33 * slw;
	double M1433 = aaw * sl * x[1];
	double M1533 = -aaw * cl * x[1];
	double M1633 = -M33 * s1c2w + aaw * c3s4 * x[1];

	double M1243 = -M43 * clw;
	double M1343 = -M43 * slw;
	double M1443 = aaw * cl * x[3];
	double M1543 = aaw * cl * x[4];
	double M1643 = -M43 * s1c2w - M53;

	double M1253 = -M53 * clw;
	double M1353 = -M53 * slw;
	double M1453 = aaw * sl * x[3];
	double M1553 = aaw * sl * x[4];
	double M1653 = -M53 * s1c2w + M43;

	dx[7] = -t1 * (lamM[0] * (x[8] * M1121 + x[9] * M1131) + lamM[1] * (x[7] * M1112 + x[8] * M1122 + x[9] * M1132)
		+ lamM[2] * (x[8] * M1123 + x[9] * M1133 + x[10] * M1143 + x[11] * M1153 + x[12] * M1163)) - x[12] * D11;
	dx[8] = -t1 * (lamM[1] * (x[7] * M1212 + x[8] * M1222 + x[9] * M1232) + lamM[2] * (x[8] * M1223 + x[9] * M1233 +
		x[10] * M1243 + x[11] * M1253 + x[12] * M1263)) - x[12] * D12;
	dx[9] = -t1 * (lamM[1] * (x[7] * M1312 + x[8] * M1322 + x[9] * M1332) + lamM[2] * (x[8] * M1323 + x[9] * M1333 +
		x[10] * M1343 + x[11] * M1353 + x[12] * M1363)) - x[12] * D13;
	dx[10] = -t1 * lamM[2] * (x[8] * M1423 + x[9] * M1433 + x[10] * M1443 + x[11] * M1453 + x[12] * M1463);
	dx[11] = -t1 * lamM[2] * (x[8] * M1523 + x[9] * M1533 + x[10] * M1543 + x[11] * M1553 + x[12] * M1563);
	dx[12] = -t1 * (lamM[0] * (x[8] * M1621 + x[9] * M1631) + lamM[1] * (x[7] * M1612 + x[8] * M1622 + x[9] * M1632)
		+ lamM[2] * (x[8] * M1623 + x[9] * M1633 + x[10] * M1643 + x[11] * M1653 + x[12] * M1663)) - x[12] * D16;

	dx[13] = -Tmax * u / x[6] / x[6] * lamM2;

	return 1;
}

// 在时间最优轨道转移或交会问题中，用末端时刻的14维状态，来计算隐含的lambda0
double get_lambda0_ee_top_14d_tran_rend_tf(double t, const double* x, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;
	double Gms = pthis->m_muNU, Tmax = pthis->m_Tmax, Isp = pthis->m_Isp, gg0 = pthis->m_g0;

	double cl = cos(x[5]);
	double sl = sin(x[5]);
	double w = 1.0 + x[1] * cl + x[2] * sl;
	double s2 = 1.0 + x[3] * x[3] + x[4] * x[4];
	double aa = sqrt(x[0] / Gms);
	double aaw = aa / w;
	double s3c4 = x[3] * sl - x[4] * cl;
	double M12 = aaw * 2.0 * x[0];
	double M21 = aa * sl;
	double M22 = aaw * ((1.0 + w) * cl + x[1]);
	double M31 = -aa * cl;
	double M32 = aaw * ((1.0 + w) * sl + x[2]);
	double M43 = aaw * s2 * cl / 2.0;
	double M53 = aaw * s2 * sl / 2.0;
	double M63 = aaw * s3c4;
	double M33 = M63 * x[1];
	double M23 = -M63 * x[2];
	double D6 = sqrt(Gms * x[0]) * w * w / x[0] / x[0];
	double lamM[3];

	lamM[0] = -x[8] * M21 - x[9] * M31;
	lamM[1] = -x[7] * M12 - x[8] * M22 - x[9] * M32;
	lamM[2] = -x[8] * M23 - x[9] * M33 - x[10] * M43 - x[11] * M53 - x[12] * M63;
	double lamM2 = sqrt(lamM[0] * lamM[0] + lamM[1] * lamM[1] + lamM[2] * lamM[2]);

	double u = 1.0; //时间最优问题中始终满推

	double t1 = Tmax * u / x[6] / lamM2;
	double dx[7];
	dx[0] = t1 * M12 * lamM[1];
	dx[1] = t1 * (M21 * lamM[0] + M22 * lamM[1] + M23 * lamM[2]);
	dx[2] = t1 * (M31 * lamM[0] + M32 * lamM[1] + M33 * lamM[2]);
	dx[3] = t1 * M43 * lamM[2];
	dx[4] = t1 * M53 * lamM[2];
	dx[5] = t1 * M63 * lamM[2];
	dx[6] = -Tmax * u / Isp / gg0;

	return -(x[7] * dx[0] + x[8] * dx[1] + x[9] * dx[2] + x[10] * dx[3] + x[11] * dx[4] + x[12] * dx[5] + x[13] * dx[6]);
}

double ham_ee_top_14d(double t, const double* x, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;
	double Gms = pthis->m_muNU, Tmax = pthis->m_Tmax, Isp = pthis->m_Isp, gg0 = pthis->m_g0;

	double cl = cos(x[5]);
	double sl = sin(x[5]);
	double w = 1.0 + x[1] * cl + x[2] * sl;
	double s2 = 1.0 + x[3] * x[3] + x[4] * x[4];
	double aa = sqrt(x[0] / Gms);
	double aaw = aa / w;
	double s3c4 = x[3] * sl - x[4] * cl;
	double M12 = aaw * 2.0 * x[0];
	double M21 = aa * sl;
	double M22 = aaw * ((1.0 + w) * cl + x[1]);
	double M31 = -aa * cl;
	double M32 = aaw * ((1.0 + w) * sl + x[2]);
	double M43 = aaw * s2 * cl / 2.0;
	double M53 = aaw * s2 * sl / 2.0;
	double M63 = aaw * s3c4;
	double M33 = M63 * x[1];
	double M23 = -M63 * x[2];
	double D6 = sqrt(Gms * x[0]) * w * w / x[0] / x[0];
	double lamM[3];

	lamM[0] = -x[8] * M21 - x[9] * M31;
	lamM[1] = -x[7] * M12 - x[8] * M22 - x[9] * M32;
	lamM[2] = -x[8] * M23 - x[9] * M33 - x[10] * M43 - x[11] * M53 - x[12] * M63;
	double lamM2 = sqrt(lamM[0] * lamM[0] + lamM[1] * lamM[1] + lamM[2] * lamM[2]);

	double u = 1.0; //时间最优问题中始终满推

	double t1 = Tmax * u / x[6] / lamM2;
	double dx[7];
	dx[0] = t1 * M12 * lamM[1];
	dx[1] = t1 * (M21 * lamM[0] + M22 * lamM[1] + M23 * lamM[2]);
	dx[2] = t1 * (M31 * lamM[0] + M32 * lamM[1] + M33 * lamM[2]);
	dx[3] = t1 * M43 * lamM[2];
	dx[4] = t1 * M53 * lamM[2];
	dx[5] = t1 * M63 * lamM[2] + D6;
	dx[6] = -Tmax * u / Isp / gg0;

	return x[7] * dx[0] + x[8] * dx[1] + x[9] * dx[2] + x[10] * dx[3] + x[11] * dx[4] + x[12] * dx[5] + x[13] * dx[6] + 1.0;
}

void x2alpha_ee_top_14d(const double* x, double& pp, double& u, double* alpha, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;
	double Gms = pthis->m_muNU, Tmax = pthis->m_Tmax, Isp = pthis->m_Isp, gg0 = pthis->m_g0;

	double cl = cos(x[5]);
	double sl = sin(x[5]);
	double w = 1.0 + x[1] * cl + x[2] * sl;
	double s2 = 1.0 + x[3] * x[3] + x[4] * x[4];
	double aa = sqrt(x[0] / Gms);
	double aaw = aa / w;
	double s3c4 = x[3] * sl - x[4] * cl;
	double M12 = aaw * 2.0 * x[0];
	double M21 = aa * sl;
	double M22 = aaw * ((1.0 + w) * cl + x[1]);
	double M31 = -aa * cl;
	double M32 = aaw * ((1.0 + w) * sl + x[2]);
	double M43 = aaw * s2 * cl / 2.0;
	double M53 = aaw * s2 * sl / 2.0;
	double M63 = aaw * s3c4;
	double M33 = M63 * x[1];
	double M23 = -M63 * x[2];
	double D6 = sqrt(Gms * x[0]) * w * w / x[0] / x[0];
	double lamM[3];

	lamM[0] = -x[8] * M21 - x[9] * M31;
	lamM[1] = -x[7] * M12 - x[8] * M22 - x[9] * M32;
	lamM[2] = -x[8] * M23 - x[9] * M33 - x[10] * M43 - x[11] * M53 - x[12] * M63;
	double lamM2 = sqrt(lamM[0] * lamM[0] + lamM[1] * lamM[1] + lamM[2] * lamM[2]);

	pp = -Isp * gg0 * lamM2 / x[6] - x[13];
	u = 1.0;
	alpha[0] = lamM[0] / lamM2;
	alpha[1] = lamM[1] / lamM2;
	alpha[2] = lamM[2] / lamM2;
}

////////////////////燃料最优////////////////////

double rho_u(double pp, double epsi)
{
	double u = 0.0;
	if (LowThrustBasic::fop_homo_flag == QS)
	{
		//二次同伦
		if (pp > epsi)
			u = 0.0;
		else if (pp < -epsi)
			u = 1.0;
		else
			u = 0.5 - pp / 2.0 / epsi;
	}
	else if (LowThrustBasic::fop_homo_flag == LS)
	{
		//对数同伦
		u = 2.0 * epsi / (pp + 2.0 * epsi + sqrt(pp * pp + 4.0 * epsi * epsi));
	}
	else if (LowThrustBasic::fop_homo_flag == HTS)
	{
		//双曲正切同伦
		u = 0.5 * (1.0 + tanh(-pp / epsi));
	}
	else if (LowThrustBasic::fop_homo_flag == L2S)
	{
		//L2同伦
		u = 0.5 * (1.0 - pp / sqrt(pp * pp + epsi * epsi));
	}

	return u;
}

/*
* 14维动力学方程、积分型性能指标
* para[6]：引力系数、最大推力、比冲、g0、epsi、lambda0
*/
int dyn_ee_fop_14d(double t, const double* x, double* dx, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;
	double mu = pthis->m_muNU, Tmax = pthis->m_Tmax, Isp = pthis->m_Isp, gg0 = pthis->m_g0;
	double epsi = pthis->m_epsi_fop;
	double lambda0 = pthis->m_lambda0_fop;

	double cl = cos(x[5]);
	double sl = sin(x[5]);
	double w = 1.0 + x[1] * cl + x[2] * sl;
	double s2 = 1.0 + x[3] * x[3] + x[4] * x[4];
	double aa = sqrt(x[0] / mu);
	double aaw = aa / w;
	double s3c4 = x[3] * sl - x[4] * cl;
	double M12 = aaw * 2.0 * x[0];
	double M21 = aa * sl;
	double M22 = aaw * ((1.0 + w) * cl + x[1]);
	double M31 = -aa * cl;
	double M32 = aaw * ((1.0 + w) * sl + x[2]);
	double M43 = aaw * s2 * cl / 2.0;
	double M53 = aaw * s2 * sl / 2.0;
	double M63 = aaw * s3c4;
	double M33 = M63 * x[1];
	double M23 = -M63 * x[2];
	double D6 = sqrt(mu * x[0]) * w * w / x[0] / x[0];
	double lamM[3];

	lamM[0] = -x[8] * M21 - x[9] * M31;
	lamM[1] = -x[7] * M12 - x[8] * M22 - x[9] * M32;
	lamM[2] = -x[8] * M23 - x[9] * M33 - x[10] * M43 - x[11] * M53 - x[12] * M63;
	double lamM2 = sqrt(lamM[0] * lamM[0] + lamM[1] * lamM[1] + lamM[2] * lamM[2]);
	//------------------------------------------------------------------
	//u值
	double pp = 1.0 - Isp * gg0 * lamM2 / x[6] / lambda0 - x[13] / lambda0;
	double u = rho_u(pp, epsi);
	//-------------------------------------------------------------------

	//printf("rho: %.20f, u: %.20f\n", pp, u);

	double t1 = Tmax * u / x[6] / lamM2;
	dx[0] = t1 * M12 * lamM[1];
	dx[1] = t1 * (M21 * lamM[0] + M22 * lamM[1] + M23 * lamM[2]);
	dx[2] = t1 * (M31 * lamM[0] + M32 * lamM[1] + M33 * lamM[2]);
	dx[3] = t1 * M43 * lamM[2];
	dx[4] = t1 * M53 * lamM[2];
	dx[5] = t1 * M63 * lamM[2] + D6;
	dx[6] = -Tmax * u / Isp / gg0;

	double M1112 = 1.5 * M12 / x[0];
	double M1121 = 0.5 * M21 / x[0];
	double M1122 = 0.5 * M22 / x[0];
	double M1123 = 0.5 * M23 / x[0];
	double M1131 = 0.5 * M31 / x[0];
	double M1132 = 0.5 * M32 / x[0];
	double M1133 = 0.5 * M33 / x[0];
	double M1143 = 0.5 * M43 / x[0];
	double M1153 = 0.5 * M53 / x[0];
	double M1163 = 0.5 * M63 / x[0];

	double s1c2 = -x[1] * sl + x[2] * cl;
	double slw = sl / w;
	double clw = cl / w;
	double s1c2w = s1c2 / w;
	double c3s4 = x[3] * cos(x[5]) + x[4] * sin(x[5]);

	double D11 = -1.5 * D6 / x[0];
	double D12 = D6 * 2.0 * clw;
	double D13 = D6 * 2.0 * slw;
	double D16 = D6 * 2.0 * s1c2w;

	double M1212 = -M12 * clw;
	double M1312 = -M12 * slw;
	double M1612 = -M12 * s1c2w;

	double M1621 = aa * cl;
	double M1631 = aa * sl;

	double M1222 = -M22 * clw + aaw * (cl * cl + 1.0);
	double M1322 = -M22 * slw + aaw * sl * cl;
	double M1622 = -M22 * s1c2w + aaw * (s1c2 * cl - (1.0 + w) * sl);

	double M1232 = -M32 * clw + aaw * sl * cl;
	double M1332 = -M32 * slw + aaw * (sl * sl + 1.0);
	double M1632 = -M32 * s1c2w + aaw * ((1.0 + w) * cl + s1c2 * sl);

	double M1263 = -M63 * clw;
	double M1363 = -M63 * slw;
	double M1463 = aaw * sl;
	double M1563 = -aaw * cl;
	double M1663 = -M63 * s1c2w + aaw * c3s4;

	double M1223 = -M23 * clw;
	//double M1323 = -M23 * slw + M23 / x[2];
	double M1323 = -M23 * slw - aaw * s3c4;
	double M1423 = -aaw * sl * x[2];
	double M1523 = aaw * cl * x[2];
	double M1623 = -M23 * s1c2w - aaw * c3s4 * x[2];

	//double M1233 = -M33 * clw + M33 / x[1];
	double M1233 = -M33 * clw + aaw * s3c4;
	double M1333 = -M33 * slw;
	double M1433 = aaw * sl * x[1];
	double M1533 = -aaw * cl * x[1];
	double M1633 = -M33 * s1c2w + aaw * c3s4 * x[1];

	double M1243 = -M43 * clw;
	double M1343 = -M43 * slw;
	double M1443 = aaw * cl * x[3];
	double M1543 = aaw * cl * x[4];
	double M1643 = -M43 * s1c2w - M43 * tan(x[5]);

	double M1253 = -M53 * clw;
	double M1353 = -M53 * slw;
	double M1453 = aaw * sl * x[3];
	double M1553 = aaw * sl * x[4];
	//double M1653 = -M53 * s1c2w + M53 / tan(x[5]);
	double M1653 = -M53 * s1c2w + aaw * s2 * cl / 2.0;

	dx[7] = -t1 * (lamM[0] * (x[9] * M1131 + x[8] * M1121) + lamM[1] * (x[7] * M1112 + x[8] * M1122 + x[9] * M1132)
		+ lamM[2] * (x[8] * M1123 + x[9] * M1133 + x[10] * M1143 + x[11] * M1153 + x[12] * M1163)) - x[12] * D11;
	dx[8] = -t1 * (lamM[1] * (x[7] * M1212 + x[8] * M1222 + x[9] * M1232) + lamM[2] * (x[8] * M1223 + x[9] * M1233 +
		x[10] * M1243 + x[11] * M1253 + x[12] * M1263)) - x[12] * D12;
	dx[9] = -t1 * (lamM[1] * (x[7] * M1312 + x[8] * M1322 + x[9] * M1332) + lamM[2] * (x[8] * M1323 + x[9] * M1333 +
		x[10] * M1343 + x[11] * M1353 + x[12] * M1363)) - x[12] * D13;
	dx[10] = -t1 * lamM[2] * (x[8] * M1423 + x[9] * M1433 + x[10] * M1443 + x[11] * M1453 + x[12] * M1463);
	dx[11] = -t1 * lamM[2] * (x[8] * M1523 + x[9] * M1533 + x[10] * M1543 + x[11] * M1553 + x[12] * M1563);
	dx[12] = -t1 * (lamM[0] * (x[8] * M1621 + x[9] * M1631) + lamM[1] * (x[7] * M1612 + x[8] * M1622 + x[9] * M1632)
		+ lamM[2] * (x[8] * M1623 + x[9] * M1633 + x[10] * M1643 + x[11] * M1653 + x[12] * M1663)) - x[12] * D16;

	dx[13] = -Tmax * u / x[6] / x[6] * lamM2;

	return 1;
}

void x2alpha_ee_fop_14d(const double* x, double& pp, double& u, double* alpha, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;
	double mu = pthis->m_muNU, Tmax = pthis->m_Tmax, Isp = pthis->m_Isp, gg0 = pthis->m_g0;
	double epsi = pthis->m_epsi_fop;
	double lambda0 = pthis->m_lambda0_fop;

	double cl = cos(x[5]);
	double sl = sin(x[5]);
	double w = 1.0 + x[1] * cl + x[2] * sl;
	double s2 = 1.0 + x[3] * x[3] + x[4] * x[4];
	double aa = sqrt(x[0] / mu);
	double aaw = aa / w;
	double s3c4 = x[3] * sl - x[4] * cl;
	double M12 = aaw * 2.0 * x[0];
	double M21 = aa * sl;
	double M22 = aaw * ((1.0 + w) * cl + x[1]);
	double M31 = -aa * cl;
	double M32 = aaw * ((1.0 + w) * sl + x[2]);
	double M43 = aaw * s2 * cl / 2.0;
	double M53 = aaw * s2 * sl / 2.0;
	double M63 = aaw * s3c4;
	double M33 = M63 * x[1];
	double M23 = -M63 * x[2];
	double D6 = sqrt(mu * x[0]) * w * w / x[0] / x[0];
	double lamM[3];

	lamM[0] = -x[8] * M21 - x[9] * M31;
	lamM[1] = -x[7] * M12 - x[8] * M22 - x[9] * M32;
	lamM[2] = -x[8] * M23 - x[9] * M33 - x[10] * M43 - x[11] * M53 - x[12] * M63;
	double lamM2 = sqrt(lamM[0] * lamM[0] + lamM[1] * lamM[1] + lamM[2] * lamM[2]);
	//------------------------------------------------------------------
	//u值
	pp = 1.0 - Isp * gg0 * lamM2 / x[6] / lambda0 - x[13] / lambda0;
	u = rho_u(pp, epsi);
	alpha[0] = lamM[0] / lamM2;
	alpha[1] = lamM[1] / lamM2;
	alpha[2] = lamM[2] / lamM2;
}

double ham_ee_fop_14d(double t, const double* x, const void* para)
{
	LowThrustBasic* pthis = (LowThrustBasic*)para;
	double mu = pthis->m_muNU, Tmax = pthis->m_Tmax, Isp = pthis->m_Isp, gg0 = pthis->m_g0;
	double epsi = pthis->m_epsi_fop;
	double lambda0 = pthis->m_lambda0_fop;

	double cl = cos(x[5]);
	double sl = sin(x[5]);
	double w = 1.0 + x[1] * cl + x[2] * sl;
	double s2 = 1.0 + x[3] * x[3] + x[4] * x[4];
	double aa = sqrt(x[0] / mu);
	double aaw = aa / w;
	double s3c4 = x[3] * sl - x[4] * cl;
	double M12 = aaw * 2.0 * x[0];
	double M21 = aa * sl;
	double M22 = aaw * ((1.0 + w) * cl + x[1]);
	double M31 = -aa * cl;
	double M32 = aaw * ((1.0 + w) * sl + x[2]);
	double M43 = aaw * s2 * cl / 2.0;
	double M53 = aaw * s2 * sl / 2.0;
	double M63 = aaw * s3c4;
	double M33 = M63 * x[1];
	double M23 = -M63 * x[2];
	double D6 = sqrt(mu * x[0]) * w * w / x[0] / x[0];
	double lamM[3];

	lamM[0] = -x[8] * M21 - x[9] * M31;
	lamM[1] = -x[7] * M12 - x[8] * M22 - x[9] * M32;
	lamM[2] = -x[8] * M23 - x[9] * M33 - x[10] * M43 - x[11] * M53 - x[12] * M63;
	double lamM2 = sqrt(lamM[0] * lamM[0] + lamM[1] * lamM[1] + lamM[2] * lamM[2]);
	//------------------------------------------------------------------
	//u值
	double pp = 1.0 - Isp * gg0 * lamM2 / x[6] / lambda0 - x[13] / lambda0;
	double u = rho_u(pp, epsi);
	//-------------------------------------------------------------------

	//printf("rho: %.20f, u: %.20f\n", pp, u);

	double t1 = Tmax * u / x[6] / lamM2;
	double dx[7];
	dx[0] = t1 * M12 * lamM[1];
	dx[1] = t1 * (M21 * lamM[0] + M22 * lamM[1] + M23 * lamM[2]);
	dx[2] = t1 * (M31 * lamM[0] + M32 * lamM[1] + M33 * lamM[2]);
	dx[3] = t1 * M43 * lamM[2];
	dx[4] = t1 * M53 * lamM[2];
	dx[5] = t1 * M63 * lamM[2] + D6;
	dx[6] = -Tmax * u / Isp / gg0;

	return x[7] * dx[0] + x[8] * dx[1] + x[9] * dx[2] + x[10] * dx[3] + x[11] * dx[4] + x[12] * dx[5] + x[13] * dx[6] + lambda0 * Tmax * u / Isp / gg0;
}

