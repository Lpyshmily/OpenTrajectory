#include "Homotopy.h"

#include <cmath>

// Advances the continuation parameter with adaptive steps.
int solve_homotopy(double parameterSuccess, double parameterTarget, double* solution,
                  const HomotopySolver& solver, double parameterTolerance,
                  double minimumStep)
{
	if (solution == nullptr || !solver || parameterTolerance <= 0.0 || minimumStep <= 0.0)
	{
		return 0;
	}

	if (std::fabs(parameterTarget - parameterSuccess) <= parameterTolerance)
	{
		return 1;
	}

	while (std::fabs(parameterTarget - parameterSuccess) > parameterTolerance)
	{
		double step = parameterTarget - parameterSuccess;
		while (true)
		{
			double parameterTry = parameterSuccess + step;
			if (solver(parameterTry, solution) != 0)
			{
				parameterSuccess = parameterTry;
				break;
			}

			step *= 0.5;
			if (std::fabs(step) < minimumStep)
			{
				return 0;
			}
		}
	}

	return 1;
}
