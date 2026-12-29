#ifndef PSO_H
#define PSO_H

#include "config.h"
#include "map.h"

typedef struct {
    double best_fitness;
    double best_power_kw;
    double best_efficiency;
    double best_dist_violation;
    int best_obstacles;

    double time_total;
    double time_compute;
    double time_comm;
} PSOResult;

int pso_run_mpi(const Config *cfg, const TopoMap *map, int rank, int size, PSOResult *out_result);

#endif
