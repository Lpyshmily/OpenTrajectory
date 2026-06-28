#ifndef CONSTANTS_H
#define CONSTANTS_H

#include <cmath>

//PI
const double DPI = 3.1415926535897932384626433832795;
const double D2PI = 6.283185307179586476925286766559;
const double D2R = 0.017453292519943295769236907684886;
const double R2D = 57.295779513082320876798154814105;

//各大行星编号，天体常数，参考自STK文件
//0=太阳，1=水星，2=金星，3=地球，4=火星，5=木星，6=土星，7=天王星，8=海王星，9=冥王星，10=月球
const double GM_Planets[11] = { 1.32712440018e+20,  2.203209000000e+13,  3.248585920790e+14,
                      3.986004415000e+14,  4.282837564100e+13,  1.267127648382e+17,
                      3.794058536168e+16,  5.794557628118e+15,  6.836534878892e+15,
                      9.769998557980e+11,  4.902800305555e+12 }; //m^3/s^2，默认为天体系统的引力常数
//各大行星参考半径
const double R_Planets[11] = { 695508000.0,  2439000.0,  6051000.0,
                      6378136.3,    3396000.0,  71492000.0,
                      60330000.0,   26200000.0, 25225000.0,
                      1151000.0,    1738000.0 }; //m

//太阳、地球相关常数
const double GMofSun = 1.32712440018e20; //m^3/s^2
const double AU = 1.49597870691e11;//(m)
const double GMofEarth = 3.98600441500e14; //m^3/s^2
const double g0ofEarth = 9.80665; //m/s^2
const double LUofEarth = 6378136.3;
const double EarthRefRadius = 6378137.0; //m
const double MeanObliquityEclipticJ2000 = 84381.448 / 3600.0 * D2R; //J2000平黄赤交角，角秒转为弧度

//时间相关
const double JD_MJD = 2400000.5;
const double MJDJ2000 = 51544.5;
const double Day2Second = 86400.0;

//const double J2Re2_dyn = 0.0;
const double J2Re2_dyn = 4.841653717360e-4 * sqrt(5);


#endif // CONSTANTS_H
