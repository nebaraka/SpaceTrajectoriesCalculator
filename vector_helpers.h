#pragma once

#include "SpiceUsr.h"


// Vector processing functions
SpiceDouble vector_module(const SpiceDouble r[3]);

void add_vector(const SpiceDouble r1[3], const SpiceDouble r2[3], const int addition_coefficient, SpiceDouble result[3]);

void multiply_vector_by_number(const SpiceDouble r[3], const SpiceDouble lambda, SpiceDouble result[3]);

SpiceDouble scalar_production(const SpiceDouble a[3], const SpiceDouble b[3]);

SpiceDouble get_cos_theta(const SpiceDouble r1[3], const SpiceDouble r2[3]);
