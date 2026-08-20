// We find r_final for each time between 0 and t_arrival (we have it from the beginnig like 150 days)

//r_final is defined as a linear combination of two vectors r_final = f*r0 + g*v0
//where f & g are lagrangian coefficients

//To calculate lagrangian coefficients we calculate universal anomaly (like adjusted angle of an elliptic/hiperbolic/parabolic orbit) 
//of that specific r_final point

//To calculate the anomaly we use Universal Kepler Equation t(x). It calculates t knowing r0, v0 & x0, Alpha, MU. 
//We minimize (t(x) - t_arrival_i) -> 0, finding x
//Universal Kepler equation calculates time from the initial orbit point to the point with anomaly x

#include "kepler_propagation.h"
#include "stumpff_functions.h"
#include "vector_helpers.h"

#include <stdio.h>
#include <math.h>

static void universal_kepler_equation(const SpiceDouble x, const SpiceDouble Alpha, const SpiceDouble r0[3], const SpiceDouble v0[3], const SpiceDouble MU, SpiceDouble* f) { 
    //Goal: find optimal x
    //MU - global gravitational constant
    //Alpha - orbit energy. It's potential + kinetic
    //z = Alpha*x*x - stumpff functions take Z as an input

    SpiceDouble z = Alpha * x * x;

    SpiceDouble r0_module = vector_module(r0);

    *f = scalar_production(r0, v0) * (1 / sqrt(MU)) * x * x * calculate_stumpff_c(z) + 
        (1 - Alpha * r0_module) * x * x * x * calculate_stumpff_s(z) + r0_module * x;
}

static void universal_kepler_equation_derivative(const SpiceDouble x, const SpiceDouble Alpha, const SpiceDouble r0[3], const SpiceDouble v0[3], const SpiceDouble MU, SpiceDouble* f) {


    SpiceDouble z = Alpha * x * x;

    SpiceDouble r0_module = vector_module(r0);

    *f = scalar_production(r0, v0) * (1 / sqrt(MU)) * x * (1 - z * calculate_stumpff_c(z)) + 
        (1 - Alpha * r0_module) * x * x * calculate_stumpff_s(z) + r0_module;
}


static void kepler_propagation(const SpiceDouble r0[3], const SpiceDouble v0[3], const SpiceDouble dt, TrajectoryPoint *tp) {

    const SpiceDouble MU = 1.327124e11;
    const SpiceDouble DELTA = 1e-5;

    SpiceDouble v0_module = vector_module(v0);
    SpiceDouble r0_module = vector_module(r0);

    SpiceDouble Alpha = 1 / r0_module - v0_module*v0_module / MU;

    int counter = 0;

    SpiceDouble F, F_d;
    SpiceDouble x = 0;

    do {

        universal_kepler_equation(x, Alpha, r0, v0, MU, &F);
        universal_kepler_equation_derivative(x, Alpha, r0, v0, MU, &F_d);

        //adjust x using f derivative
        x = x - F / F_d;

        ++counter;

    } while ((F - sqrt(MU) * dt >= DELTA) | (counter > MAXITER_KEPLER));

    

    SpiceDouble z = Alpha * x * x;

    SpiceDouble stumpff_c = calculate_stumpff_c(z);
    SpiceDouble stumpff_s = calculate_stumpff_s(z);

    SpiceDouble f = 1.0 - (x * x / r0_module) * stumpff_c;
    SpiceDouble g = dt - (x * x * x / sqrt(MU)) * stumpff_s;

    SpiceDouble r0f[3], v0g[3];
    multiply_vector_by_number(r0, f, r0f);
    multiply_vector_by_number(v0, g, v0g);


    SpiceDouble r_final[3], v_final[3];
    add_vector(r0f, v0g, 1, r_final);


    SpiceDouble r_final_module;
    r_final_module = vector_module(r_final);

    SpiceDouble f_dot = sqrt(MU) * x * (z * stumpff_s - 1) / ( r_final_module * r0_module );
    SpiceDouble g_dot = 1 - x * x * stumpff_c / r_final_module;

    SpiceDouble r0f_dot[3], v0g_dot[3];
    multiply_vector_by_number(r0, f_dot, r0f_dot);
    multiply_vector_by_number(v0, g_dot, v0g_dot);

    add_vector(r0f_dot, v0g_dot, 1, v_final);

    tp->time = dt;
    vequ_c(r_final, tp->r);
    vequ_c(v_final, tp->v);
}


void build_trajectories(const SpiceDouble r0[3], const int iterations, const SpiceDouble H, LambertSolution solutions[MAXITER]) {
    //read trajectory.csv row by row
    //for each row take dt
    //call kepler_propagation() for each 1 0:dt
    //save t,r_final for each t to visualizations.csv
        
    int iter = 0;
    // SpiceDouble z; not used 
    SpiceDouble dt_calc;
    SpiceDouble v0[3];

    for (int i = 0; i < iterations; ++i) {

        iter = solutions[i].iteration;
        // z = solutions[i].z; not used
        dt_calc = solutions[i].time;
        vequ_c(solutions[i].velocity, v0);

        printf("Iteration %d: dt = %f, v = [%.2f, %.2f, %.2f]\n", iter, dt_calc, v0[0], v0[1], v0[2]);

        char filename[256];
        snprintf(filename, sizeof(filename), "trajectories/kepler_trajectory_%03d.bin", iter);

        FILE *f = fopen(filename, "wb");
        if (f == NULL) {
            printf("Error: Could not open file for writing!\n");
            return;
        }

        TrajectoryPoint tp;

        for (int t = 0; t < dt_calc; t+=H) {
            kepler_propagation(r0, v0, t, &tp);

            fwrite(&tp, sizeof(TrajectoryPoint), 1, f);
        }
    }

}