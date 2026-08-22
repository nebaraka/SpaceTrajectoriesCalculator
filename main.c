#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>

#include "spice_helpers.h"
#include "io_helpers.h"
#include "vector_helpers.h"
#include "lambert_solver.h"
#include "kepler_propagation.h"
#include "rk4_solver.h"
#include "nr_solver.h"
#include "array_helpers.h"




// Main computing function
void compute_ideal_trajectory(const char* a, const char* b, const char* date_a, const char* date_b, const int days_to_fly) {

    const SpiceDouble H = 1800.0;
    const int DT = 24 * 3600;
    
    const SpiceDouble time_to_fly = days_to_fly * 24 * 3600; // In seconds

    SpiceDouble et1, et2;
    SpiceDouble state1[6], state2[6], r1[3], r2[3];
    SpiceDouble lt1, lt2;


    str2et_c(date_a, &et1);
    str2et_c(date_b, &et2);

    get_body_location(a, et1, state1, &lt1);
    get_body_location(b, et2, state2, &lt2);

    for (int i = 0; i < 3; ++i) {
        r1[i] = state1[i];
        r2[i] = state2[i];
    }

    int iterations;
    SpiceDouble velocity[3]; 
    LambertSolution solutions[MAXITER];
    iterations = lambert_method(r1, r2, time_to_fly, velocity, solutions);

    if (iterations == -1) {
        printf("Lambert method failed to converge with %d iterations", MAXITER);
    } else {
        printf("Calculated velocity is {%lf, %lf, %lf}\n", velocity[0], velocity[1], velocity[2]);
        printf("Calculated |v| is %lf\n", vector_module(velocity));

        build_trajectories(r1, iterations, H, solutions);

        printf("Trajectories were succesfully saved.\n");
    }
    
    const int active_planets = 6;
    const char *planets[] = {"10", "2", "399", "301", "4", "5"};
    size_t steps = (size_t)ceil(time_to_fly / DT);
    size_t total_elements = active_planets * steps * 6;
    SpiceDouble *grid = (SpiceDouble *)malloc(total_elements * sizeof(SpiceDouble));
    if (grid == NULL) {
        printf("Error: Out of memory!\n");
        return;
    }
    SpiceDouble *mus = (SpiceDouble *)malloc(active_planets * sizeof(SpiceDouble));
    if (mus == NULL) {
        printf("Error: Out of memory!\n");
        return;
    }

    int dim;
    SpiceDouble coordinates[6];
    for (int planet = 0; planet < active_planets; ++planet) {
        for (int t = 0; t < time_to_fly; t+=DT) {
            get_body_location(planets[planet], et1+t, coordinates, &lt1);
            for (int i = 0; i < 6; ++i) {
                grid[get_idx(planet, t/DT, i, (int)ceil(time_to_fly/DT))] = coordinates[i];
            }
        }
        bodvrd_c(planets[planet], "GM", 1, &dim, &mus[planet]); //get MU for planet
    }



    SpiceDouble r_rk4[3];
    TrajectoryPoint tp;
    tp.time = time_to_fly;
    vequ_c(r1, tp.r);
    vequ_c(velocity, tp.v);
    runge_kutta(&tp, grid, DT, mus, active_planets, et1, H, r_rk4);
    printf("RK4 calculated r is {%lf, %lf, %lf}\n", r_rk4[0], r_rk4[1], r_rk4[2]);
    printf("Origianl r is {%lf, %lf, %lf}\n", r2[0], r2[1], r2[2]);
    SpiceDouble r_delta[3];
    add_vector(r2, r_rk4, -1, r_delta);
    SpiceDouble r_delta_mod = vector_module(r_delta);
    printf("Difference = %lf\n", r_delta_mod);


    SpiceDouble v_adjusted[3], r_final[3], r_final_delta[3], r_final_delta_module;
    clock_t start_time = clock();
    newton_raphson(r2, &tp, grid, DT, mus, active_planets, et1, H, v_adjusted, r_final);
    clock_t end_time = clock();
    double time_spent = (double)(end_time - start_time) / CLOCKS_PER_SEC;
    printf("NR solver run time = %lf\n", time_spent);
    printf("Initial velocity is {%lf, %lf, %lf}\n", velocity[0], velocity[1], velocity[2]);
    printf("V adjusted is {%lf, %lf, %lf}\n", v_adjusted[0], v_adjusted[1], v_adjusted[2]);
    SpiceDouble v_delta[3];
    add_vector(velocity, v_adjusted, -1, v_delta);
    SpiceDouble v_delta_mod = vector_module(v_delta);
    printf("Velocity difference = %lf\n", v_delta_mod);
    add_vector(r2, r_final, -1, r_final_delta);
    r_final_delta_module = vector_module(r_final_delta);
    printf("Optimized r = %lf %lf %lf\n", r_final[0], r_final[1], r_final[2]);
    printf("R difference %lf", r_final_delta_module);

    free(grid);
    free(mus);
}


int main() {

	furnsh_c("pck/gm_de440.tpc");

	furnsh_c("lsk/naif0012.tls");
	furnsh_c("spk/planets/de440.bsp");
	furnsh_c("pck/pck00011.tpc");

    init_trajectories_folder();

	compute_ideal_trajectory("399", "4", "2026 MAR 02 12:00:00", "2026 JUN 10 12:00:00", 100); // 2


    kclear_c();

    return 0;
}