#include <math.h>

#include "vector_helpers.h"


// Vector processing functions
SpiceDouble vector_module(SpiceDouble* r) {
    return sqrt(r[0]*r[0] + r[1]*r[1] + r[2]*r[2]);
}

void add_vector(SpiceDouble* r1, SpiceDouble* r2, int addition_coefficient, SpiceDouble* result) {

    for (int i = 0; i < 3; ++i) {
        result[i] = r1[i] + addition_coefficient * r2[i];
    }
}

void multiply_vector_by_number(SpiceDouble* r, SpiceDouble lambda, SpiceDouble* result) {

    for (int i = 0; i < 3; ++i) {
        result[i] = lambda * r[i];
    }
}

SpiceDouble scalar_production(SpiceDouble* a, SpiceDouble* b) {
    SpiceDouble result = 0.0;
    
    for (int i = 0; i < 3; ++i) {
        result += a[i]*b[i];
    }

    return result;
}

SpiceDouble get_cos_theta(SpiceDouble* r1, SpiceDouble* r2) {
    SpiceDouble result = scalar_production(r1, r2)/(vector_module(r1)*vector_module(r2));
    if (result > 1.0) result = 1.0;
    if (result < -1.0) result = -1.0;
    return result;
}