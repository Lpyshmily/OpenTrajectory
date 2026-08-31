#ifndef HOMOTOPY_H
#define HOMOTOPY_H

#include <functional>

using HomotopySolver = std::function<int(double, double*)>;

// Advances the continuation parameter with adaptive steps.
int solve_homotopy(double parameterSuccess, double parameterTarget, double* solution,
                  const HomotopySolver& solver, double parameterTolerance = 1.0e-5,
                  double minimumStep = 1.0e-5);

#endif
