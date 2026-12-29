#ifndef WAKE_H
#define WAKE_H

#include "config.h"
#include "map.h"

typedef struct {
    double fitness;
    double total_power_kw;
    double ideal_power_kw;
    double efficiency;
    double dist_violation;
    int obstacle_count;
} EvalResult;

void wake_evaluate_layout(const Config *cfg, const TopoMap *map, const double *positions,
                          double *out_speeds, double *out_powers, EvalResult *result);
double turbine_power(const Config *cfg, double u);

#endif
