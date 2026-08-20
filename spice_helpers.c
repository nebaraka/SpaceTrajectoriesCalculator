#include "spice_helpers.h"

void get_body_location(const char* target, const SpiceDouble et, SpiceDouble r[3], SpiceDouble* lt) {

    spkpos_c(target, et, "ECLIPJ2000", "NONE", "10", r, lt);

}