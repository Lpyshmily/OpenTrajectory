#ifndef _ODE45_H_
#define _ODE45_H_
#include<math.h>
#include<iostream>
#include<stdio.h>

#include <functional>

//ode45对微分方程fun(x为状态量, dx为导数, para为所需的参数集)变步长积分
//NumPoint为变步长积分的点数, work为需要开避的工作数组，大小为维数n的10倍，AbsTol为绝对误差数值，维数为n，RelTo为相对误差
//NormControl为1时表示需要进行此项控制，MaxStep表示最大迭代次数限制，取负值时表示不限制，InitialStep表示初始猜测步长，取负时表示自动猜测步长
//变步长积分的中间结果在文件fid中，若fid=NULL表示不保存中间结果，而只保存最终结果到x。
int ode45(int (*fun)(double t, const double* x, double* dx, const void* para), double* x, const void* para,
    double t0, double tf, int n, int& NumPoint, double* work, const double* AbsTol, double RelTol = 1.0e-3,
    int NormControl = 0, double MaxStep = -1, double InitialStep = -1, FILE* fid = NULL);

int integral_ode45(int (*function)(double t, const double* s, double* ds, const void* para),
    const double* s0, double* s1, int n, double t_start, double t_end, const void* para,
    double abstol_value = 1e-12, double reltol = 1e-10, int NormControl = 0, double MaxStep = -1, double InitialStep = -1);

int integral_ode45(int (*function)(double t, const double* s, double* ds, const void* para),
    const double* s0, double* s1, int n, double t_start, double t_end, const void* para, FILE* fid,
    double abstol_value = 1e-12, double reltol = 1e-10, int NormControl = 0, double MaxStep = -1, double InitialStep = -1);


// 事件检测相关

struct Event
{
	std::function<double(double, const double*, const void*)> condition;  // 条件函数
	std::function<void(double, const double*, const void*)> callback;           // 回调函数
	bool direction;            // true: 正方向过零, false: 负方向过零
	double last_time;          // 上次触发时间
	bool event_occurred;      // true: 事件触发后停止积分, false: 继续积分（默认）

	Event() : direction(false), last_time(-1e9), event_occurred(false) {}
};

int integral_ode45_with_event(int (*function)(double t, const double* s, double* ds, const void* para),
	const double* s0, double* s1, int n, double t_start, double t_end, const void* para, Event& event,
	double abstol_value = 1e-12, double reltol = 1e-10, int NormControl = 0, double MaxStep = -1, double InitialStep = -1);


#endif