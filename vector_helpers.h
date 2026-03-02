#ifndef VECTOR_HELPERS_H
#define VECTOR_HELPERS_H

#include "SpiceUsr.h"


// Vector processing functions
SpiceDouble vector_module(SpiceDouble* r);

void add_vector(SpiceDouble* r1, SpiceDouble* r2, int addition_coefficient, SpiceDouble* result);

void multiply_vector_by_number(SpiceDouble* r, SpiceDouble lambda, SpiceDouble* result);

SpiceDouble scalar_production(SpiceDouble* a, SpiceDouble* b);

SpiceDouble get_cos_theta(SpiceDouble* r1, SpiceDouble* r2);

#endif