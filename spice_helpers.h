#pragma once

#include "SpiceUsr.h"

void get_body_location(const char* target, const SpiceDouble et, 
    SpiceDouble state[6], SpiceDouble* lt);