#ifndef LOWTHRUSTBASICEX_H
#define LOWTHRUSTBASICEX_H

#include "Constants.h"
#include "basic_math.h"
#include "basic_orbit.h"

#include "LowThrustBasic.h"

// Runs the Earth-to-Venus fuel-optimal example.
void test_Earth2Venus_fop();

// Runs the Earth-to-Flora time-optimal example.
void test_Earth2Flora_top();

void test_GTO2GEO_top_tran_global();

#endif
