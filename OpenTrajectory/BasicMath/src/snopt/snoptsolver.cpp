#include "snoptsolver.h"
#include "snoptProblem.h"

int SnoptASolve(My_fp usrfunA, int n, int nec, int nic, double xlow[], double xupp[], double x[], double F[],
	const char *prtfile, int summOn, const char *probName, int maxiter)
{
	snoptProblem ToyProb(summOn);
	// Allocate and initialize;
	integer neF = 1 + nec + nic;
	integer lenA = n * neF;

	integer *iAfun = new integer[lenA];
	integer *jAvar = new integer[lenA];
	doublereal *A = new doublereal[lenA];

	integer lenG = n * neF;
	integer *iGfun = new integer[lenG];
	integer *jGvar = new integer[lenG];

	doublereal *xmul = new doublereal[n];
	integer    *xstate = new    integer[n];

    doublereal* Flow = new doublereal[neF];
    doublereal* Fupp = new doublereal[neF];
	doublereal *Fmul = new doublereal[neF];
	integer    *Fstate = new integer[neF];

	integer nxnames = 1;
	integer nFnames = 1;
	char *xnames = new char[nxnames * 8];
	char *Fnames = new char[nFnames * 8];

	integer    ObjRow = 0;
	doublereal ObjAdd = 0;

	// Keep F(x) exactly as usrfun computes it.  Do not let snJac move
	// affine rows into A, because additive constants are not represented in A.
	integer neA = 0;
	integer neG = lenG;
	for (int i = 0; i < lenA; ++i)
	{
		iAfun[i] = 0;
		jAvar[i] = 0;
		A[i] = 0.0;
	}
	for (int i = 0; i < neF; ++i)
	{
		for (int j = 0; j < n; ++j)
		{
			const int index = i * n + j;
			iGfun[index] = i;
			jGvar[index] = j;
		}
	}

	for (int i = 0; i < n; i++)
	{
		xstate[i] = 0;
		xmul[i] = 0.0;
	}

    Flow[0] = -1e20;
    Fupp[0] = 1e20;
    for (int i = 1; i < 1 + nec; i++)
    {
        Flow[i] = 0;
        Fupp[i] = 0;
    }
    for (int i = 1 + nec; i < 1 + nec + nic; i++)
    {
        Flow[i] = -1e20;
        Fupp[i] = 0;
    }

	for (int i = 0; i < neF; i++)
	{
		Fmul[i] = 0;
		Fstate[i] = 0;
	}

	// Load the data for ToyProb ...
	ToyProb.setPrintFile(prtfile);
	ToyProb.setProblemSize(n, neF);
	ToyProb.setObjective(ObjRow, ObjAdd);
	ToyProb.setA(lenA, iAfun, jAvar, A);
	ToyProb.setNeA(neA);
	ToyProb.setG(lenG, iGfun, jGvar);
	ToyProb.setNeG(neG);
	ToyProb.setX(x, xlow, xupp, xmul, xstate);
	ToyProb.setF(F, Flow, Fupp, Fmul, Fstate);
	ToyProb.setXNames(xnames, nxnames);
	ToyProb.setFNames(Fnames, nFnames);
	ToyProb.setProbName(probName);
	ToyProb.setUserFun(usrfunA);
	ToyProb.setIntParameter("Derivative option", 0);
	if (maxiter > 0)
		ToyProb.setIntParameter("Major iteration limit", maxiter);

	integer Cold = 0, Basis = 1, Warm = 2;

	int info = ToyProb.solve(Cold);

	delete[]iAfun;  delete[]jAvar;  delete[]A;
	delete[]iGfun;  delete[]jGvar;

	delete[]xmul;   delete[]xstate;

	delete[]Fmul;   delete[]Fstate;

	delete[]xnames; delete[]Fnames;

	return info;
}
