#pragma once

#include "SpiceUsr.h"

#include "types.h"
#include "lambert_solver.h"

#define MAXITER_KEPLER 10000

void build_trajectories(const SpiceDouble r0[3], const int iterations, const SpiceDouble H, LambertSolution solutions[MAXITER]);
