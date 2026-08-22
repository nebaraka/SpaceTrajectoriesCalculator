#include "SpiceUsr.h"
#include "types.h"

void newton_raphson(const SpiceDouble r_target[3], const TrajectoryPoint *tp, 
    const SpiceDouble *grid, int DT, const SpiceDouble *mus, const int active_planets, 
    const SpiceDouble et, 
    const SpiceDouble H, SpiceDouble v_adjusted[3], SpiceDouble r_final[3]);