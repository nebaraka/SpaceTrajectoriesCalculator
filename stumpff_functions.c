#include <math.h>

#include "stumpff_functions.h"


//Stumpff functions
SpiceDouble calculate_stumpff_c(SpiceDouble z) { // C
    if (z == 0.0) {
        return 1/2.0;
    }
    else if (z > 0.0) {
        return (1 - cos(sqrt(z))) / z;
    }
    else if (z < 0.0) {
        return (cosh(sqrt(-z)) - 1) / -z;
    }
    else {
        return -0;
    }
}

SpiceDouble calculate_stumpff_s(SpiceDouble z) { // S
    if (z == 0.0) {
        return 1/6.0;
    }
    else if (z > 0.0) {
        return (sqrt(z) - sin(sqrt(z))) / (sqrt(z) * sqrt(z) * sqrt(z));
    }
    else if (z < 0.0) {
        return (sinh(sqrt(-z)) - sqrt(-z)) / (sqrt(-z) * sqrt(-z) * sqrt(-z));
    }
    else {
        return -0;
    }
}