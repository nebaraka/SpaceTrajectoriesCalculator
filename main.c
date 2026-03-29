#include <stdio.h>


#include "vector_helpers.h"
#include "lambert_solver.h"
#include "kepler_propagation.h"


// CSPICE celestial body location function
void get_body_location(const char* target, const SpiceDouble* et, SpiceDouble* state, SpiceDouble* lt) {

    spkpos_c(target, *et, "ECLIPJ2000", "NONE", "10", state, lt);

}


// Main computing function
void compute_ideal_trajectory(char* a, char* b, char* date_a, char* date_b, int days_to_fly) {
    
    const SpiceDouble time_to_fly = days_to_fly * 24 * 3600; // In seconds

    SpiceDouble et1, et2;
    SpiceDouble r1[3], r2[3];
    SpiceDouble lt1, lt2;


    str2et_c(date_a, &et1);
    str2et_c(date_b, &et2);

    get_body_location(a, &et1, r1, &lt1);
    get_body_location(b, &et2, r2, &lt2);

    SpiceDouble velocity[3]; 
    lambert_method(r1, r2, time_to_fly, velocity);

    printf("Calculated velocity is {%lf, %lf, %lf}\n", velocity[0], velocity[1], velocity[2]);
    printf("Calculated |v| is %lf\n", vector_module(velocity));

    build_trajectories(r1);

    printf("Trajectories were succesfully saved.\n");
}


int main() {

	furnsh_c("lsk/naif0012.tls");
	furnsh_c("spk/planets/de440.bsp");
	furnsh_c("pck/pck00011.tpc");

	compute_ideal_trajectory("399", "2", "2026 MAR 02 12:00:00", "2026 JUN 10 12:00:00", 100); // 2


    return 0;
}