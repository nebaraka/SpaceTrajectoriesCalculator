// We find r_final for each time between 0 and t_arrival (we have it from the beginnig like 150 days)

//r_final is defined as a linear combination of two vectors r_final = f*r0 + g*v0
//where f & g are lagrangian coefficients

//To calculate lagrangian coefficients we calculate universal anomaly (like adjusted angle of an elliptic/hiperbolic/parabolic orbit) 
//of that specific r_final point

//To calculate the anomaly we use Universal Kepler Equation t(x). It calculates t knowing r0, v0 & x0, Alpha, MU. 
//We minimize (t(x) - t_arrival_i) -> 0, finding x
//Universal Kepler equation calculates time from the initial orbit point to the point with anomaly x

#include "stumpff_functions.h"
#include "vector_helpers.h"

#include <stdio.h>
#include <math.h>

static void universal_kepler_equation(SpiceDouble x, SpiceDouble Alpha, SpiceDouble* r0, SpiceDouble* v0, const SpiceDouble MU, SpiceDouble* f) { 
    //Goal: find optimal x
    //MU - global gravitational constant
    //Alpha - orbit energy. It's potential + kinetic
    //z = Alpha*x*x - stumpff functions take Z as an input

    SpiceDouble z = Alpha * x * x;

    SpiceDouble v0_module = vector_module(v0);
    SpiceDouble r0_module = vector_module(r0);

    *f = scalar_production(r0, v0) * (1 / sqrt(MU)) * x * x * calculate_stumpff_c(z) + 
        (1 - Alpha * r0_module) * x * x * x * calculate_stumpff_s(z) + r0_module * x;
}

static void universal_kepler_equation_derivative(SpiceDouble x, SpiceDouble Alpha, SpiceDouble* r0, SpiceDouble* v0, const SpiceDouble MU, SpiceDouble* f) {


    SpiceDouble z = Alpha * x * x;

    SpiceDouble v0_module = vector_module(v0);
    SpiceDouble r0_module = vector_module(r0);

    *f = scalar_production(r0, v0) * (1 / sqrt(MU)) * x * (1 - z * calculate_stumpff_c(z)) + 
        (1 - Alpha * r0_module) * x * x * calculate_stumpff_s(z) + r0_module;
}


static void kepler_propagation(SpiceDouble* r0, SpiceDouble* v0, SpiceDouble dt) {

    const SpiceDouble MU = 1.327124e11;
    const SpiceDouble PI = pi_c();
    const int MAXITER = 1e4;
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

    } while ((F - sqrt(MU) * dt >= DELTA) | (counter > MAXITER));

    

    SpiceDouble z = Alpha * x * x;

    SpiceDouble f = 1.0 - (x * x / r0_module) * calculate_stumpff_c(z);
    SpiceDouble g = dt - (x * x * x / sqrt(MU)) * calculate_stumpff_s(z);

    SpiceDouble *r0f, *v0g;
    multiply_vector_by_number(r0, f, r0f);
    multiply_vector_by_number(v0, g, v0g);

    SpiceDouble *r_final;
    add_vector(r0f, v0g, 1, r_final);
}


void build_trajectories(SpiceDouble *r0) {
    //read trajectory.csv row by row
    //for each row take dt
    //call kepler_propagation() for each 1 0:dt
    //save t,r_final for each t to visualizations.csv

    FILE *file = fopen("trajectory.csv", "r");
    if (file == NULL) {
        printf("Error: unable to open trajectory.csv!\n");
        return;
    }

    char line[1024];

    if(fgets(line, sizeof(line), file) == NULL) {
        printf("File is empty or contains just one line!\n");
        fclose(file);
        return;
    }
        
    int iter;
    SpiceDouble z, dt_calc, vx, vy, vz;
    SpiceDouble v0[3];

    while (fgets(line, sizeof(line), file) != NULL) {

        int parsed_items = sscanf(line, "%d,%lf,%lf,%lf,%lf,%lf", &iter, &z, &dt_calc, &vx, &vy, &vz);

        v0[0] = vx;
        v0[1] = vy;
        v0[2] = vz;

        if (parsed_items == 6) {
            printf("Iteration %d: dt = %f, v = [%.2f, %.2f, %.2f]\n", iter, dt_calc, vx, vy, vz);

            kepler_propagation(r0, v0, dt_calc);
        } else {
            printf("Bad line is skipped: %s\n", line);
        }
    }

    fclose(file);
}