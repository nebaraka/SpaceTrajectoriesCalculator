#include <stdio.h>
#include <math.h>

#include "vector_helpers.h"
#include "lambert_solver.h"


//Stumpff functions
static SpiceDouble calculate_stumpff2(SpiceDouble z) { // C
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

static SpiceDouble calculate_stumpff3(SpiceDouble z) { // S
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


// Lagrangian coefficients 
static SpiceDouble calculate_lagrange_f(SpiceDouble y, SpiceDouble z, SpiceDouble* r1) {
    return 1 - y / vector_module(r1);
}

static SpiceDouble calculate_lagrange_g(SpiceDouble y, SpiceDouble z, SpiceDouble MU, SpiceDouble A) {
    return A * sqrt(y / MU);
}

// Velocity vector calculation function
static void calculate_velocity_vector(SpiceDouble* r1, SpiceDouble* r2, SpiceDouble* velocity, SpiceDouble y, SpiceDouble z, SpiceDouble dt, SpiceDouble MU, 
    SpiceDouble A) {

    SpiceDouble lagrange_f = calculate_lagrange_f(y, z, r1);
    SpiceDouble lagrange_g = calculate_lagrange_g(y, z, MU, A);
    SpiceDouble inverted_lagrange_g = 1.0 / lagrange_g;

    SpiceDouble f_r1[3];
    
    multiply_vector_by_number(r1, lagrange_f, f_r1);

    SpiceDouble r2_minus_f_r1[3];
    add_vector(r2, f_r1, -1, r2_minus_f_r1);

    multiply_vector_by_number(r2_minus_f_r1, inverted_lagrange_g, velocity);
}



// Calculate geometric constant
static SpiceDouble calculate_constant_a(SpiceDouble* r1, SpiceDouble* r2) {

    SpiceDouble cos_theta = get_cos_theta(r1, r2);

    SpiceDouble c_z = r1[0]*r2[1] - r1[1]*r2[0];

    SpiceDouble A = sqrt(vector_module(r1) * vector_module(r2) * (1.0 + cos_theta));

    return c_z >= 0.0 ? A : -A;
}



// Z optimization functions

static SpiceDouble calculate_t(SpiceDouble z, SpiceDouble* r1, SpiceDouble* r2, const SpiceDouble MU, const SpiceDouble A) {

    // Stumpff functions output
    SpiceDouble c2 = calculate_stumpff2(z);
    SpiceDouble c3 = calculate_stumpff3(z);

    printf("z = {%lf}\n", z);
    printf("c2 = {%lf}\n", c2);
    printf("c3 = {%lf}\n", c3);

    // Modified distance between A & B
    SpiceDouble y = vector_module(r1) + vector_module(r2) - A * (1 - z * c3) / sqrt(c2);

    // Universal anomaly
    SpiceDouble x = sqrt(y / c2);

    // Calculated time
    SpiceDouble dt_calc = (x*x*x * c3 + A * sqrt(y)) / sqrt(MU);

    return dt_calc;
}


void lambert_method(SpiceDouble* r1, SpiceDouble* r2, SpiceDouble dt, SpiceDouble* velocity) {

    const SpiceDouble MU = 1.327124e11;
    const SpiceDouble PI = pi_c();
    const int MAXITER = 50;
    const SpiceDouble DELTA = 1e-5;
    const SpiceDouble A = calculate_constant_a(r1, r2);


    //TODO: make z = 0
    SpiceDouble z = 0.0;
    SpiceDouble dz = 0.0;
    SpiceDouble dt_calc = 0.0;
    SpiceDouble dt_calc_delta = 0.0;
    SpiceDouble dt_derivative = 0.0;

    int counter = 0;

    do {
        // Calculated time
        dt_calc = calculate_t(z, r1, r2, MU, A);

        // Calculate derivative
        dt_calc_delta = calculate_t(z + DELTA, r1, r2, MU, A);
        dt_derivative = (dt_calc_delta - dt_calc) / DELTA;

        // Adjust z
        dz = (dt_calc - dt) / dt_derivative;

        // Step constraint
        if (abs(dz) > 2) dz = 2*dz/abs(dz); 

        // Lower bound
        if (z - dz < -4*PI*PI) {
            z = -4*PI*PI;
        }
        else {
            z = z - dz;
        }

        ++counter;
        
        printf("counter = {%d}\n", counter);
        // printf("dt_calc = {%lf}\n", dt_calc);
        // printf("dt = {%lf}\n", dt);

    } while ((abs(dt - dt_calc) > 1e-6) | (counter > MAXITER));

    if (counter > MAXITER) {
        printf("Lambert method finished by exceeding MAXITER value\n");
    }
    else {
        printf("Lambert method finished by converging to specified dt\n");
    }

    printf("Original dt value = {%lf}\n", dt);
    printf("z = %lf\n", z);
    printf("|r1| = %lf\n", vector_module(r1));
    printf("MU = {%lf}\n", MU);
    printf("Calculated dt value = {%lf}\n", dt_calc);
    // printf("r2 value = %lf, %lf, %lf\n", r2[0], r2[1], r2[2]);

    SpiceDouble c2 = calculate_stumpff2(z);
    SpiceDouble c3 = calculate_stumpff3(z);
    SpiceDouble y = vector_module(r1) + vector_module(r2) - A * (1 - z * c3) / sqrt(c2);

    calculate_velocity_vector(r1, r2, velocity, y, z, dt, MU, A);
}

