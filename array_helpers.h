#pragma once
#include <stdio.h>

static inline size_t get_idx(size_t planet, size_t step, size_t coord, size_t total_steps) {
    return planet * (total_steps * 6) + step * 6 + coord;
}