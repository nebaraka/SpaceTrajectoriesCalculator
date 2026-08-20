#pragma once

#include "SpiceUsr.h"

void get_body_location(const char* target, const SpiceDouble et, 
    SpiceDouble r[3], SpiceDouble* lt);