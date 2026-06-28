#include "ODE45.h"
#include <cstring>

//using namespace ODE45_;

double eps(double t)
{
	if(t==0)
		return pow(2.0, -1074.0);
	else
		return pow(2.0, -52.0+floor(log(fabs(t))/log(2.0)));
}

//符号函数
template<class T> inline int sign(const T& x)
{
	if (x > 0)
		return 1;
	else if (x < 0)
		return -1;
	else
		return 0;
}

//求最大值
template <class T>
inline T max(T x, T y)
{
	return (x > y) ? x : y;
}


//求最小值
template <class T>
inline T min(T x, T y)
{
	return (x < y) ? x : y;
}

//求1,2,inf-范数
double norm(const double* vec, int n, int type)
{
	int i;
	double res=0.0;
	if(type==1)
	{
		for(i=0;i<n;i++)
		{
			if(vec[i]>=0)
				res+=vec[i];
			else
				res-=vec[i];
		}
	}
	else if(type==2)
	{
		for(i=0;i<n;i++)
			res+=vec[i]*vec[i];
		res=sqrt(res);
	}
	else
	{
		for(i=0;i<n;i++) 
		{
			if(vec[i]>=0.0)
			{
				if(vec[i]>res)
					res=vec[i];
			}
			else
			{
				if(-vec[i]>res)
					res=-vec[i];
			}
		}
	}
	return res;
}


int ode45(int (*fun)(double t, const double* x, double* dx, const void* para), double* x, const void* para,
	double t0, double tf, int n, int& NumPoint, double* work, const double* AbsTol, double RelTol,
	int NormControl, double MaxStep, double InitialStep, FILE* fid)
{
	// Stats
	int flag = 0, odeflag = 0;
    int done;
	int nsteps, nfailed, nfevals, tdir, nofailed, MaxIter = 1000000;
	double rtol, normx, t, powth, hmax, hmin, absh, rh, h, tnew, normxnew, errwt, err, temp;
	int i, j, k;
	double* xnew = &work[9 * n];
	double hB[7][6] = { 0.0 };
	nsteps = 0;
	nfailed = 0;
	nfevals = 0;

	// Handle solver arguments
	tdir = sign(tf - t0);
	flag = fun(t0, x, work, para);
	if (flag < 1)
	{
		odeflag = 0; goto Final;
	}
	rtol = RelTol;
	if (rtol < 100.0 * eps(1.0))
		rtol = 100.0 * eps(1.0);
	normx = 0.0;
	work[7 * n] = AbsTol[0] / rtol;
	if (NormControl)
		normx = norm(x, n, 2);
	else
		for (i = 1; i < n; i++)
			work[7 * n + i] = AbsTol[i] / rtol;
	if (MaxStep > 0.0)
		hmax = min(fabs(tf - t0), MaxStep);
	else
		hmax = min(fabs(tf - t0), fabs(0.1 * (tf - t0)));

	nfevals = nfevals + 1;

	t = t0;
	// Allocate memory if we're generating output.
	// alloc in chunks
	NumPoint = 1;
	if (fid)
	{
		fprintf(fid, "%22.14e", t);
		for (i = 0; i < n; i++)
			fprintf(fid, "%24.14e", x[i]);
		fflush(fid);
	}

	// Initialize method parameters.
	powth = 1.0 / 5.0;
	static const double A[6] = { 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0 };
	static const double B[7][6] =
	{ {1.0 / 5.0,	3.0 / 40.0,	44.0 / 45.0,	19372.0 / 6561.0,		9017.0 / 3168.0,		35.0 / 384.0		},
		{0.0,		9.0 / 40.0,	-56.0 / 15.0,	-25360.0 / 2187.0,	-355.0 / 33.0,		0.0				},
		{0.0,		0.0,		32.0 / 9.0,	64448.0 / 6561.0,		46732.0 / 5247.0,		500.0 / 1113.0	},
		{0.0,		0.0,		0.0,		-212.0 / 729.0,		49.0 / 176.0,			125.0 / 192.0		},
		{0.0,		0.0,		0.0,		0.0,				-5103.0 / 18656.0,	-2187.0 / 6784.0	},
		{0.0,		0.0,		0.0,		0.0,				0.0,				11.0 / 84.0		},
		{0.0,		0.0,		0.0,		0.0,				0.0,				0.0				} };
	static const double E[7] = { 71.0 / 57600.0, 0.0, -71.0 / 16695.0, 71.0 / 1920.0, -17253.0 / 339200.0, 22.0 / 525.0, -1.0 / 40.0 };
	hmin = 16.0 * eps(t);
	if (InitialStep <= 0.0)
	{
		// Compute an initial step size h using y'(t).
		absh = min(hmax, fabs(tf - t0));
		if (NormControl)
			rh = (norm(work, n, 2) / max(normx, work[7 * n])) / (0.8 * pow(rtol, powth));
		else
		{
			for (i = 0; i < n; i++)
				xnew[i] = work[i] / max(fabs(x[i]), work[7 * n + i]);
			rh = norm(xnew, n, 3) / (0.8 * pow(rtol, powth));
		}
		/*rh=norm(work,n,3)/max(fabs(x[i]),work[7*n+i])/(0.8*pow(rtol, powth));*/
		if (absh * rh > 1.0)
			absh = 1.0 / rh;
		absh = max(absh, hmin);
	}
	else
		absh = min(hmax, max(hmin, InitialStep));

	// THE MAIN LOOP
	done = 0;
	while (!done)
	{
		// By default, hmin is a small number such that t+hmin is only slightly
		// different than t.  It might be 0 if t is 0.
		hmin = 16.0 * eps(t);
		absh = min(hmax, max(hmin, absh));    // couldn't limit absh until new hmin
		h = tdir * absh;

		// Stretch the step if within 10// of tf-t.
		if (1.1 * absh >= fabs(tf - t))
		{
			h = tf - t;
			absh = fabs(h);
			done = 1;
		}

		// LOOP FOR ADVANCING ONE STEP.
		nofailed = 1;                      // no failed attempts
		while (1)
		{
			for (i = 0; i < 7; i++)
				for (j = i; j < 6; j++)
					hB[i][j] = h * B[i][j];
			for (k = 0; k < 5; k++)
			{
				for (i = 0; i < n; i++)
				{
					work[8 * n + i] = x[i];
					for (j = 0; j <= k; j++) work[8 * n + i] += work[j * n + i] * hB[j][k];
				}
				flag = fun(t + h * A[k], &work[8 * n], &work[n * (k + 1)], para);
				if (flag < 1) { odeflag = 0; goto Final; }
			}
			//f(:,2) = feval(fun,t+h*A(1),y+f*hB(:,1),para);
			//f(:,3) = feval(fun,t+h*A(2),y+f*hB(:,2),para);
			//f(:,4) = feval(fun,t+h*A(3),y+f*hB(:,3),para);
			//f(:,5) = feval(fun,t+h*A(4),y+f*hB(:,4),para);
			//f(:,6) = feval(fun,t+h*A(5),y+f*hB(:,5),para);

			tnew = t + h * A[5];
			if (done)
				tnew = tf;   // Hit end point exactly.
			//h = tnew - t;      // Purify h.

			for (i = 0; i < n; i++)
			{
				xnew[i] = x[i];
				for (j = 0; j <= 5; j++) xnew[i] += work[j * n + i] * hB[j][5];
			}
			flag = fun(tnew, xnew, &work[6 * n], para);
			if (flag < 1) { odeflag = 0; goto Final; }

			nfevals = nfevals + 6;

			// Estimate the error.
			for (i = 0; i < n; i++)
			{
				work[8 * n + i] = 0.0;
				for (j = 0; j < 7; j++) work[8 * n + i] += work[j * n + i] * E[j];
			}
			if (NormControl)
			{
				normxnew = norm(xnew, n, 2);
				errwt = max(max(normx, normxnew), work[7 * n]);
				err = absh * (norm(&work[8 * n], n, 2) / errwt);
			}
			else
			{
				for (i = 0; i < n; i++)
					work[8 * n + i] /= max(max(fabs(x[i]), fabs(xnew[i])), work[7 * n + i]);
				err = absh * norm(&work[8 * n], n, 3);
			}

			// Accept the solution only if the weighted error is no more than the
			// tolerance rtol.  Estimate an h that will yield an error of rtol on
			// the next step or the next try at taking this step, as the case may be,
			// and use 0.8 of this value to avoid failures.
			if (err > rtol)                      // Failed step
			{
				nfailed = nfailed + 1;
				if (absh <= hmin)
				{
					//printf("Failure at t=%e.,...Unable to meet integration tolerances without reducing the step size below the smallest value allowed (%e) at time t.\n",t,hmin);
					odeflag = 0;
					goto Final;
				}

				if (nofailed)
				{
					nofailed = false;
					absh = max(hmin, absh * max(0.1, 0.8 * pow(rtol / err, powth)));
				}
				else
					absh = max(hmin, 0.5 * absh);
				h = tdir * absh;
				done = false;
			}
			else        // Successful step
				break;

		}

		nsteps = nsteps + 1;
		if (nsteps > MaxIter)
		{
			odeflag = 0; goto Final;
		}

		NumPoint = NumPoint + 1;
		if (fid)
		{
			fprintf(fid, "\n");
			fprintf(fid, "%22.14e", tnew);
			for (i = 0; i < n; i++)
				fprintf(fid, "%24.14e", xnew[i]);
			fflush(fid);
		}

		if (done)
			break;


		// If there were no failures compute a new h.
		if (nofailed)
		{
			// Note that absh may shrink by 0.8, and that err may be 0.
			temp = 1.25 * pow(err / rtol, powth);
			if (temp > 0.2)
				absh = absh / temp;
			else
				absh = 5.0 * absh;
		}

		// Advance the integration one step.
		t = tnew;
		for (i = 0; i < n; i++) x[i] = xnew[i];
		if (NormControl)
			normx = normxnew;
		for (i = 0; i < n; i++) work[i] = work[6 * n + i];  // Already have f(tnew,ynew)
	}
	for (i = 0; i < n; i++) x[i] = xnew[i];
	odeflag = 1;
Final:
	return odeflag;
}

int integral_ode45(int (*function)(double t, const double* s, double* ds, const void* para),
	const double* s0, double* s1, int n, double t_start, double t_end, const void* para,
	double abstol_value, double reltol, int NormControl, double MaxStep, double InitialStep)
{

	int num;
	memcpy(s1, s0, n * sizeof(double));
	double* abstol = new double[n];
	double* newwork = new double[n * 10];
	for (int i = 0; i < n; i++)  abstol[i] = abstol_value;
	int flag = ode45(function, s1, para, t_start, t_end, n, num, newwork, abstol, reltol, NormControl, MaxStep, InitialStep);
	delete[] abstol;
	delete[] newwork;
	return flag;
}

int integral_ode45(int (*function)(double t, const double* s, double* ds, const void* para),
	const double* s0, double* s1, int n, double t_start, double t_end, const void* para, FILE* fid,
	double abstol_value, double reltol, int NormControl, double MaxStep, double InitialStep)
{

	int num;
	memcpy(s1, s0, n * sizeof(double));
	double* abstol = new double[n];
	double* newwork = new double[n * 10];
	for (int i = 0; i < n; i++)  abstol[i] = abstol_value;
	int flag = ode45(function, s1, para, t_start, t_end, n, num, newwork, abstol, reltol, NormControl, MaxStep, InitialStep, fid);
	delete[] abstol;
	delete[] newwork;
	return flag;
}

// 事件检测相关

double locate_event(int (*function)(double t, const double* s, double* ds, const void* para),
	double t0, double t1, const double* s0, const double* s1,
	Event& event, const void* para, int n,
	double abstol_value, double reltol, int NormControl, double MaxStep, double InitialStep)
{
	// 简单实现：使用二分法
	const double tol = 1e-12;
	double t_low = t0, t_high = t1;
	double* state_mid = new double[n];

	int MaxIter = 50;

	for (int i = 0; i < MaxIter; i++)  // 最大迭代次数
	{
		double t_mid = (t_low + t_high) / 2.0;

		// 积分到中点
		int num;
		double* work = new double[n * 10];
		double* abstol = new double[n];
		for (int j = 0; j < n; j++) abstol[j] = abstol_value;

		std::memcpy(state_mid, s0, n * sizeof(double));
		int flag = ode45(function, state_mid, para, t0, t_mid,
			n, num, work, abstol, reltol, NormControl, MaxStep, InitialStep);

		delete[] work;
		delete[] abstol;

		if (flag == 0)
		{
			delete[] state_mid;
			return -1.0;
		}

		double cond_mid = event.condition(t_mid, state_mid, para);
		double cond_low = event.condition(t_low, s0, para);

		if ((event.direction && cond_low <= 0.0 && cond_mid > 0.0) ||
			(!event.direction && cond_low >= 0.0 && cond_mid < 0.0))
		{
			t_high = t_mid;
		}
		else
		{
			t_low = t_mid;
		}

		if (t_high - t_low < tol)
		{
			break;
		}
	}

	delete[] state_mid;
	return (t_low + t_high) / 2.0;
}

// 从t_start积分到t_end
// 如果中间没有触发事件检测，就正常积分
// 如果中间触发了事件检测，那就只积分到事件发生的时刻，把event.last_time设置为事件发生的时刻，把event_occurred置为true
int integral_ode45_with_event(int (*function)(double t, const double* s, double* ds, const void* para),
	const double* s0, double* s1, int n, double t_start, double t_end, const void* para, Event& event,
	double abstol_value, double reltol, int NormControl, double MaxStep, double InitialStep)
{
	// 1. 初始化
	int num;
	std::memcpy(s1, s0, n * sizeof(double));
	double* abstol = new double[n];
	double* newwork = new double[n * 10];
	for (int i = 0; i < n; i++)  abstol[i] = abstol_value;

    int flag = ode45(function, s1, para, t_start, t_end, n, num, newwork, abstol, reltol, NormControl, MaxStep, InitialStep);
    if (flag == 0)
    {
        delete[] abstol;
        delete[] newwork;
        return flag;
    }

    // 2. 判断是否触发事件检测
    event.event_occurred = false;

    double prev_time = t_start;
    double current_time = t_end;
    double* prev_state = new double[n];
    double* current_state = new double[n];
    std::memcpy(prev_state, s0, n * sizeof(double));
    std::memcpy(current_state, s1, n * sizeof(double));

    double prev_condition = event.condition(prev_time, prev_state, para);
    double curr_condition = event.condition(current_time, current_state, para);

    if (event.direction)
    {
        event.event_occurred = (prev_condition <= 0.0 && curr_condition > 0.0);
    }
    else
    {
        event.event_occurred = (prev_condition >= 0.0 && curr_condition < 0.0);
    }

    // 3. 如果检测到事件，精确定位并处理
    if (event.event_occurred)
    {
        // 使用二分法或插值法精确定位事件时间
        double t_event = locate_event(function, prev_time, current_time, prev_state, current_state, event,
            para, n, abstol_value, reltol, NormControl, MaxStep, InitialStep);
        if (t_event < 0)  // 定位失败
        {
            delete[] abstol;
            delete[] newwork;
            delete[] current_state;
            delete[] prev_state;
            return 0;
        }

        if (fabs(t_event - event.last_time) < 1e-9)
        {
            event.event_occurred = false;
        }
        else
        {
            // 重新积分到事件点
            flag = ode45(function, prev_state, para, prev_time, t_event,
                n, num, newwork, abstol, reltol, NormControl, MaxStep, InitialStep);
            if (flag == 0)
            {
                delete[] abstol;
                delete[] newwork;
                delete[] current_state;
                delete[] prev_state;
                return flag;
            }

            // 在事件点处执行回调
            event.callback(t_event, prev_state, para);
            event.last_time = t_event;

            // 更新当前状态和时间
            std::memcpy(current_state, prev_state, n * sizeof(double));
            current_time = t_event;

            std::memcpy(s1, current_state, n * sizeof(double));
        }
    }

	// 4. 清理
	delete[] abstol;
	delete[] newwork;
	delete[] current_state;
	delete[] prev_state;

	return flag;
}
