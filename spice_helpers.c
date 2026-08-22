#include "spice_helpers.h"

void get_body_location(const char* target, const SpiceDouble et, SpiceDouble state[6], SpiceDouble* lt) {

    spkezr_c(target, et, "ECLIPJ2000", "NONE", "10", state, lt);

}