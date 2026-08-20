#pragma once

#include "SpiceUsr.h"

typedef struct {
    int iteration;
    SpiceDouble z;
    SpiceDouble time;
    SpiceDouble velocity[3];
} LambertSolution;


typedef struct {
    SpiceDouble time;
    SpiceDouble r[3];
    SpiceDouble v[3];
} TrajectoryPoint;
