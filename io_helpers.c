#include "io_helpers.h"

#include <stdio.h>
#include <stdlib.h>

void init_trajectories_folder(void) {
    system("if not exist trajectories mkdir trajectories");
    system("del /Q trajectories\\*.csv 2>nul");
}
