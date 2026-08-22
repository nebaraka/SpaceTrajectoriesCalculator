#include "rk4_solver.h"
#include "array_helpers.h"


static void ermit_interpolation(const SpiceDouble r0[3], const SpiceDouble r1[3], 
    const SpiceDouble v0[3], const SpiceDouble v1[3], SpiceDouble t0, SpiceDouble t1, SpiceDouble t,
    SpiceDouble r_out[3]) {
        SpiceDouble dt = t1 - t0;
        SpiceDouble s = t / dt;

        SpiceDouble h00 = 2*s*s*s - 3*s*s + 1;
        SpiceDouble h10 = s*s*s - 2*s*s + s;
        SpiceDouble h01 = -2*s*s*s + 3*s*s;
        SpiceDouble h11 = s*s*s - s*s;

        SpiceDouble v0dt[3], v1dt[3];
        multiply_vector_by_number(v0, dt, v0dt);
        multiply_vector_by_number(v1, dt, v1dt);

        for (int i = 0; i < 3; ++i) {
            r_out[i] = h00*r0[i] + h10*v0dt[i] + h01*r1[i] + h11*v1dt[i];
        }
    }


static void rk_step(const SpiceDouble *grid, int DT, const SpiceDouble *mus, const int active_planets, 
    const SpiceDouble et, SpiceDouble time_to_fly,
    const SpiceDouble r_base[3], const SpiceDouble v_base[3],const SpiceDouble r_prev[3], 
    const SpiceDouble v_prev[3], const SpiceDouble h, SpiceDouble r_new[3], SpiceDouble v_new[3],
    SpiceDouble a[3]) {
    
    vpack_c(0.0, 0.0, 0.0, a);

    SpiceDouble delta_r_module, mu;
    SpiceDouble planet_r[3], delta_r[3];
    size_t total_steps = (size_t)time_to_fly/DT;

    //Calculate a: take all planets, calculate total gravitational force + solar wind pressure
    for (int planet = 0; planet < active_planets; ++planet) {
    
        SpiceDouble t0 = floor(et/DT), t1 = ceil(et/DT);
        if (t1 == t0) ++t1;
        SpiceDouble r0[3], r1[3], v0[3], v1[3];
        
        size_t r0_idx = get_idx(planet, t0, 0, total_steps);
        size_t v0_idx = get_idx(planet, t0, 3, total_steps);
        size_t r1_idx = get_idx(planet, t1, 0, total_steps);
        size_t v1_idx = get_idx(planet, t1, 3, total_steps);
        vequ_c(&grid[r0_idx], r0);
        vequ_c(&grid[v0_idx], v0);
        vequ_c(&grid[r1_idx], r1);
        vequ_c(&grid[v1_idx], v1);

        ermit_interpolation(r0, r1, v0, v1, t0, t1, et, planet_r);

        add_vector(planet_r, r_prev, -1, delta_r);
        delta_r_module = vector_module(delta_r);

        mu = mus[planet];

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



void runge_kutta(const TrajectoryPoint *tp, const SpiceDouble *grid, int DT, const SpiceDouble *mus, 
    const int active_planets, const SpiceDouble et, const SpiceDouble H, SpiceDouble r_final[3]) {
    //TODO: adaptive step

    int time;
    time = (int) tp->time;
    SpiceDouble r_base[3], v_base[3];
    vequ_c(tp->r, r_base);
    vequ_c(tp->v, v_base);
    SpiceDouble  et1 = et;
    et1 += 1;
    
    for (int t = 0; t < time; t+=H) {

        SpiceDouble r_calc[3], a_step0[3], 
        v_step1[3], a_step1[3], 
        v_step2[3], a_step2[3],
        v_step3[3], a_step3[3];

        rk_step(grid, DT, mus, active_planets, t, time, r_base, v_base, r_base, v_base, H/2, r_calc, v_step1, a_step0);
        rk_step(grid, DT, mus, active_planets, t, time, r_base, v_base, r_calc, v_step1, H/2, r_calc, v_step2, a_step1);
        rk_step(grid, DT, mus, active_planets, t, time, r_base, v_base, r_calc, v_step2, H, r_calc, v_step3, a_step2);
        rk_step(grid, DT, mus, active_planets, t, time, r_base, v_base, r_calc, v_step3, H, r_calc, v_step3, a_step3);

        for (int i = 0; i < 3; ++i) {
            r_base[i] += H/6.0*(v_base[i] + 2*v_step1[i] + 2*v_step2[i] + v_step3[i]);
            v_base[i] += H/6.0*(a_step0[i] + 2*a_step1[i] + 2*a_step2[i] + a_step3[i]);
        }

    }

    vequ_c(r_base, r_final);
}