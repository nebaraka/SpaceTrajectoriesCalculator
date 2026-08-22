#pragma once

#include <stdio.h>
#include <math.h>

#include "SpiceUsr.h"

#include "spice_helpers.h"
#include "vector_helpers.h"
#include "types.h"


void runge_kutta(const TrajectoryPoint *tp, const SpiceDouble *grid, int DT, const SpiceDouble *mus, 
    const int active_planets, const SpiceDouble et, const SpiceDouble H, SpiceDouble r_final[3]);
    