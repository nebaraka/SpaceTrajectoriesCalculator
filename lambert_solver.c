#include <stdio.h>
#include <math.h>

#include "vector_helpers.h"
#include "stumpff_functions.h"
#include "lambert_solver.h"

// Lagrangian coefficients 
static SpiceDouble calculate_lagrange_f(const SpiceDouble y, const SpiceDouble r1[3]) {
    return 1 - y / vector_module(r1);
}

static SpiceDouble calculate_lagrange_g(const SpiceDouble y, const SpiceDouble MU, const SpiceDouble A) {
    return A * sqrt(y / MU);
}

// Velocity vector calculation function
static void calculate_velocity_vector(const SpiceDouble r1[3], const SpiceDouble r2[3], SpiceDouble velocity[3], 
    const SpiceDouble y, const SpiceDouble MU, const SpiceDouble A) {

    SpiceDouble lagrange_f = calculate_lagrange_f(y, r1);
    SpiceDouble lagrange_g = calculate_lagrange_g(y, MU, A);
    SpiceDouble inverted_lagrange_g = 1.0 / lagrange_g;

    SpiceDouble f_r1[3];
    
    multiply_vector_by_number(r1, lagrange_f, f_r1);

    SpiceDouble r2_minus_f_r1[3];
    add_vector(r2, f_r1, -1, r2_minus_f_r1);

    multiply_vector_by_number(r2_minus_f_r1, inverted_lagrange_g, velocity);
}



// Calculate geometric constant
static SpiceDouble calculate_constant_a(const SpiceDouble r1[3], const SpiceDouble r2[3]) {

    SpiceDouble cos_theta = get_cos_theta(r1, r2);

    return sqrt(vector_module(r1) * vector_module(r2) * (1.0 + cos_theta));
}



// Z optimization functions

static SpiceDouble calculate_t(const SpiceDouble z, const SpiceDouble r1[3], const SpiceDouble r2[3], const SpiceDouble MU, const SpiceDouble A) {

    // Stumpff functions output
    SpiceDouble c2 = calculate_stumpff_c(z);
    SpiceDouble c3 = calculate_stumpff_s(z);

    printf("z = {%lf}\n", z);
    printf("c2 = {%lf}\n", c2);
    printf("c3 = {%lf}\n", c3);

    // Modified distance between A & B
    SpiceDouble y = vector_module(r1) + vector_module(r2) - A * (1 - z * c3) / sqrt(c2);

    // Universal anomaly
    SpiceDouble x = sqrt(y / c2);

    // Calculated time
    return (x*x*x * c3 + A * sqrt(y)) / sqrt(MU);

}


int lambert_method(const SpiceDouble r1[3], const SpiceDouble r2[3], const SpiceDouble dt, SpiceDouble velocity[3], LambertSolution solutions[MAXITER]) {

    //TODO: make MU extracted from SPICE
    int dim;
    SpiceDouble MU;
    bodvrd_c("10", "GM", 1, &dim, &MU); //get MU for planet
    const SpiceDouble PI = pi_c();
    const SpiceDouble DELTA = 1e-5;
    const SpiceDouble A = calculate_constant_a(r1, r2);


    SpiceDouble z = 0.0;
    SpiceDouble dz = 0.0;
    SpiceDouble dt_calc = 0.0;
    SpiceDouble dt_calc_delta = 0.0;
    SpiceDouble dt_derivative = 0.0;

    int counter = 0;

    SpiceDouble c2;
    SpiceDouble c3;
    SpiceDouble y;

    do {
        // Calculated time
        dt_calc = calculate_t(z, r1, r2, MU, A);

        // Calculate derivative
        dt_calc_delta = calculate_t(z + DELTA, r1, r2, MU, A);
        dt_derivative = (dt_calc_delta - dt_calc) / DELTA;

        // Adjust z
        dz = (dt_calc - dt) / dt_derivative;

        // Step constraint
        if (fabs(dz) > 2) dz = 2*dz/fabs(dz); 

        // Lower bound
        if (z - dz < -4*PI*PI) {
            z = -4*PI*PI;
        }
        else {
            z = z - dz;
        }
        
        printf("counter = {%d}\n", counter);

        c2 = calculate_stumpff_c(z);
        c3 = calculate_stumpff_s(z);
        y = vector_module(r1) + vector_module(r2) - A * (1 - z * c3) / sqrt(c2);

        calculate_velocity_vector(r1, r2, velocity, y, MU, A);

        solutions[counter].iteration = counter;
        solutions[counter].z = z;
        solutions[counter].time = dt_calc;
        vequ_c(velocity, solutions[counter].velocity); // copy veclocity into soulutions[counter].velocity


        ++counter;

    } while ((fabs(dt - dt_calc) > 1e-6) | (counter > MAXITER));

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

    return counter > MAXITER ? -1 : counter;
}

