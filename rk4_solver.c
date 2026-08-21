#include "rk4_solver.h"


static void rk_step(const char *planets[], const int active_planets, const SpiceDouble et,
    const SpiceDouble r_base[3], const SpiceDouble v_base[3],const SpiceDouble r_prev[3], 
    const SpiceDouble v_prev[3], const SpiceDouble h, SpiceDouble r_new[3], SpiceDouble v_new[3],
    SpiceDouble a[3]) {
    
    vpack_c(0.0, 0.0, 0.0, a);

    int dim;
    SpiceDouble lt, delta_r_module, mu;
    SpiceDouble planet_r[3], delta_r[3];

    //Calculate a: take all planets, calculate total gravitational force + solar wind pressure
    for (int planet_id = 0; planet_id < active_planets; ++planet_id) {

        get_body_location(planets[planet_id], et, planet_r, &lt);

        add_vector(planet_r, r_prev, -1, delta_r);
        delta_r_module = vector_module(delta_r);

        bodvrd_c(planets[planet_id], "GM", 1, &dim, &mu); //get MU for planet

        for (int i = 0; i < 3; ++i) {
            if (delta_r_module == 0) break;
            a[i] += mu*delta_r[i]/(delta_r_module*delta_r_module*delta_r_module);
        }
    }
    //TODO: solar wind pressure
    for (int i = 0; i < 3; ++i) {
        r_new[i] = r_base[i] + v_prev[i]*h;
        v_new[i] = v_base[i] + a[i]*h;
    }
}



void runge_kutta(const TrajectoryPoint *tp, const char *planets[], 
    const int active_planets, const SpiceDouble et, const SpiceDouble H, SpiceDouble r_final[3]) {
    //TODO: adaptive step

    int time;
    time = (int) tp->time;
    SpiceDouble r_base[3], v_base[3];
    vequ_c(tp->r, r_base);
    vequ_c(tp->v, v_base);
    
    for (int t = 0; t < time; t+=H) {

        SpiceDouble r_calc[3], a_step0[3], 
        v_step1[3], a_step1[3], 
        v_step2[3], a_step2[3],
        v_step3[3], a_step3[3];

        rk_step(planets, active_planets, et+t, r_base, v_base, r_base, v_base, H/2, r_calc, v_step1, a_step0);
        rk_step(planets, active_planets, et+t, r_base, v_base, r_calc, v_step1, H/2, r_calc, v_step2, a_step1);
        rk_step(planets, active_planets, et+t, r_base, v_base, r_calc, v_step2, H, r_calc, v_step3, a_step2);
        rk_step(planets, active_planets, et+t, r_base, v_base, r_calc, v_step3, H, r_calc, v_step3, a_step3);

        for (int i = 0; i < 3; ++i) {
            r_base[i] += H/6.0*(v_base[i] + 2*v_step1[i] + 2*v_step2[i] + v_step3[i]);
            v_base[i] += H/6.0*(a_step0[i] + 2*a_step1[i] + 2*a_step2[i] + a_step3[i]);
        }

    }

    vequ_c(r_base, r_final);
}