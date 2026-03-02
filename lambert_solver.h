#ifndef LAMBERT_SOLVER_H
#define LAMBERT_SOLVER_H

#include "SpiceUsr.h"

void lambert_method(SpiceDouble* r1, SpiceDouble* r2, SpiceDouble dt, SpiceDouble* velocity);

#endif