#include "nr_solver.h"
#include "rk4_solver.h"
#include "vector_helpers.h"

#define N_ITERATIONS 25

static void calculate_adjugate_matrix(const SpiceDouble original_matrix[3][3], SpiceDouble *det, 
    SpiceDouble result_matrix[3][3]) {

    for (int i = 0; i < 3; ++i) {
        int sign = 1;
            for (int j = 0; j < 3; ++j) {

                SpiceDouble product[2];
                product[0] = 1;
                product[1] = 1;
                int counter = 0, index = 0;

                for (int m = 0; m < 3; ++m) {
                    if (m == i) continue;
                    for (int n = 0; n < 3; ++n) {
                        
                        if (n == j) continue;
                        else {
                            if (counter % 3 == 0) index = 0;
                            else index = 1;
                            product[index] *= original_matrix[m][n];
                            ++counter;
                        }
                    }
                }
                if (i == 0) {
                    if (j == 1) sign = -1;
                    else sign = 1;
                    *det = *det + sign * original_matrix[i][j] * (product[0] - product[1]);
                }
                int sign2 = 1;
                if ((i+j == 1) | (i+j == 3)) sign2 = -1;
                else sign2 = 1;
                result_matrix[j][i] = sign2 * (product[0] - product[1]);
            }
        }
    }


void newton_raphson(const SpiceDouble r_target[3], const TrajectoryPoint *tp, 
    const SpiceDouble *grid, int DT, const SpiceDouble *mus, const int active_planets, 
    const SpiceDouble et, 
    const SpiceDouble H, SpiceDouble v_adjusted[3], SpiceDouble r_final[3]) {

    const SpiceDouble epsilon = 10;
    const SpiceDouble delta = 1e-5;
    const SpiceDouble alpha = 0.5;

    TrajectoryPoint tp_;
    tp_.time = tp->time;
    vequ_c(tp->r, tp_.r);
    vequ_c(tp->v, tp_.v);

    SpiceDouble r_rk[3], delta_r[3], delta_r_module, delta_v[3],
    r_dx[3], r_dy[3], r_dz[3];

    
    runge_kutta(&tp_, grid, DT, mus, active_planets, et, H, r_rk);

    tp_.v[0] += delta;
    runge_kutta(&tp_, grid, DT, mus, active_planets, et, H, r_dx);

    tp_.v[0] -= delta;
    tp_.v[1] += delta;
    runge_kutta(&tp_, grid, DT, mus, active_planets, et, H, r_dy);

    tp_.v[1] -= delta;
    tp_.v[2] += delta;
    runge_kutta(&tp_, grid, DT, mus, active_planets, et, H, r_dz);
    tp_.v[2] -= delta;


    SpiceDouble jacobian[3][3];
    for (int i = 0; i < 3; ++i) {
        jacobian[i][0] = (r_dx[i] - r_rk[i])/delta;
        jacobian[i][1] = (r_dy[i] - r_rk[i])/delta;
        jacobian[i][2] = (r_dz[i] - r_rk[i])/delta;
    }

    SpiceDouble det_jac = 0, adj_jac[3][3], inverse_jac[3][3];
    calculate_adjugate_matrix(jacobian, &det_jac, adj_jac);

    for (int i = 0; i < 3; ++i) 
        for (int j = 0; j < 3; ++j) 
            inverse_jac[i][j] = adj_jac[i][j] / det_jac;





    int iteration_counter = 0;

    while (1) {
        if (iteration_counter > N_ITERATIONS) {
            printf("NR solver failed to converge by exceeding max number of iterations\n");
            printf("Current calculated v = %lf %lf %lf\n", tp_.v[0], tp_.v[1], tp_.v[2]);
            return;
        }

        vpack_c(0.0, 0.0, 0.0, delta_v);

        runge_kutta(&tp_, grid, DT, mus, active_planets, et, H, r_rk);

        add_vector(r_target, r_rk, -1, delta_r);
        delta_r_module = vector_module(delta_r);

        if (delta_r_module <= epsilon) break;
        
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                delta_v[i] += inverse_jac[i][j] * delta_r[j];

        // printf("Iteration = %d \t |delta_r| = %lf \t "
        //     "v_current = %lf %lf %lf \t delta_v = %lf %lf %lf\n", 
        //     iteration_counter, delta_r_module, 
        //     tp_.v[0], tp_.v[1], tp_.v[2],
        //     delta_v[0], delta_v[1], delta_v[2]);

        SpiceDouble v_new[3], delta_v_alpha[3];
        multiply_vector_by_number(delta_v, alpha, delta_v_alpha);
        add_vector(tp_.v, delta_v_alpha, 1, v_new);
        vequ_c(v_new, tp_.v);

        ++iteration_counter;
    }

    vequ_c(tp_.v, v_adjusted);
    vequ_c(r_rk, r_final);
}