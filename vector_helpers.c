#include <math.h>

#include "vector_helpers.h"


// Vector processing functions
SpiceDouble vector_module(const SpiceDouble r[3]) {
    return sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
}

void add_vector(const SpiceDouble r1[3], const SpiceDouble r2[3], const int addition_coefficient, SpiceDouble result[3]) {

    for (int i = 0; i < 3; ++i) {
        result[i] = r1[i] + addition_coefficient * r2[i];
    }
}

void multiply_vector_by_number(const SpiceDouble r[3], const SpiceDouble lambda, SpiceDouble result[3]) {

    for (int i = 0; i < 3; ++i) {
        result[i] = lambda * r[i];
    }
}

SpiceDouble scalar_production(const SpiceDouble a[3], const SpiceDouble b[3]) {
    SpiceDouble result = 0.0;
    
    for (int i = 0; i < 3; ++i) {
        result += a[i]*b[i];
    }

    return result;
}

SpiceDouble get_cos_theta(const SpiceDouble r1[3], const SpiceDouble r2[3]) {
    SpiceDouble result = scalar_production(r1, r2)/(vector_module(r1)*vector_module(r2));
    if (result > 1.0) result = 1.0;
    if (result < -1.0) result = -1.0;
    return result;
}