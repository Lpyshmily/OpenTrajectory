#ifndef SNOPTSOLVER_H
#define SNOPTSOLVER_H

#include "snopt.h"

int SnoptASolve(My_fp usrfunA, int n, int nec, int nic, double xlow[], double xupp[], double x[], double F[],
	const char *prtfile = "", int summOn = 1, const char *probName = "", int maxiter = 0);

#endif /* SNOPTSOLVER_H */
