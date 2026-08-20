#pragma once

#include "SpiceUsr.h"

#include "types.h"

#define MAXITER 50

int lambert_method(const SpiceDouble r1[3], const SpiceDouble r2[3], const SpiceDouble dt, SpiceDouble velocity[3], LambertSolution solutions[MAXITER]);
