#include "wake.h"
#include <math.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

double turbine_power(const Config *cfg, double u) {
    if(u < cfg->cut_in_speed)
        return 0.0;
    if(u >= cfg->rated_speed)
        return cfg->rated_power_kw;

    double r = u / cfg->rated_speed;
    return cfg->rated_power_kw * r * r * r;
}

void wake_evaluate_layout(const Config *cfg, const TopoMap *map, const double *positions,
                          double *out_speeds, double *out_powers, EvalResult *result)
{
    int n = cfg->num_turbines;
    double angle_rad = cfg->wind_dir_deg * (M_PI / 180.0);
    double wx = cos(angle_rad);
    double wy = sin(angle_rad);

    double total_power = 0.0;
    double ideal_power = 0.0;
    int obstacle_count = 0;

    for(int j=0; j<n; j++) {
        double xj = positions[2*j];
        double yj = positions[2*j + 1];

        double map_val = map_sample(map, xj, yj, cfg->area_x, cfg->area_y);
        double local_factor = 1.0;
        if(map_val <= 0.0) {
            obstacle_count++;
            local_factor = 1.0;
        } else {
            local_factor = map_val;
        }

        double u_free = cfg->wind_speed * local_factor;
        ideal_power += turbine_power(cfg, u_free);

        double r0 = cfg->rotor_diameter / 2.0;
        double ct_term = 1.0 - sqrt(1.0 - cfg->ct);
        double sum_def_sq = 0.0;

        for(int i=0; i<n; i++) {
            if(i != j) {
                double dx = xj - positions[2*i];
                double dy = yj - positions[2*i + 1];

                double d_par = dx * wx + dy * wy;
                if(d_par > 0.0) {
                    double d_perp = fabs(dx * wy - dy * wx);
                    double r_wake = r0 + cfg->wake_k * d_par;

                    if(d_perp < r_wake) {
                        double exp_f = 1.0 + (cfg->wake_k * d_par) / r0;
                        double def = ct_term / (exp_f * exp_f);
                        sum_def_sq += def * def;
                    }
                }
            }
        }

        double tot_def = sqrt(sum_def_sq);
        double u_eff = u_free * (1.0 - tot_def);
        if(u_eff < 0.0) u_eff = 0.0;

        double p_j = turbine_power(cfg, u_eff);
        total_power += p_j;

        if(out_speeds != NULL) out_speeds[j] = u_eff;
        if(out_powers != NULL) out_powers[j] = p_j;
    }

    double min_dist = cfg->min_dist_factor * cfg->rotor_diameter;
    double dist_violation = 0.0;
    for(int i=0; i<n; i++) {
        for(int j=i+1; j<n; j++) {
            double dx = positions[2*i] - positions[2*j];
            double dy = positions[2*i+1] - positions[2*j+1];
            double d = sqrt(dx*dx + dy*dy);
            if(d < min_dist) {
                dist_violation += (min_dist - d);
            }
        }
    }

    double fitness = -total_power
                     + cfg->penalty_dist * dist_violation * dist_violation
                     + cfg->penalty_map * (double)obstacle_count;

    result->fitness = fitness;
    result->total_power_kw = total_power;
    result->ideal_power_kw = ideal_power;
    if(ideal_power > 0.0)
        result->efficiency = total_power / ideal_power;
    else
        result->efficiency = 0.0;
    result->dist_violation = dist_violation;
    result->obstacle_count = obstacle_count;
}
