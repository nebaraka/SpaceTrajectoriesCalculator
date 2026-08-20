#pragma once

#include <stdio.h>

#include "SpiceUsr.h"

#include "spice_helpers.h"
#include "vector_helpers.h"
#include "types.h"


void runge_kutta(const TrajectoryPoint *tp, const char *planets[], 
    const int active_planets, const SpiceDouble et, const SpiceDouble H, SpiceDouble r_final[3]);