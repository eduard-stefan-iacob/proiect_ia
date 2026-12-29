#ifndef CONFIG_H
#define CONFIG_H

#define TOPO_GBEST 0
#define TOPO_LBEST 1

#define MAX_PATH_LEN 256
#define MAX_PREFIX_LEN 128

typedef struct {
    double area_x;
    double area_y;
    int num_turbines;
    double rotor_diameter;
    double min_dist_factor;

    double wind_speed;
    double wind_dir_deg;

    double ct;
    double wake_k;
    double rated_power_kw;
    double cut_in_speed;
    double rated_speed;

    int swarm_size;
    int max_iters;
    int topology;
    int ring_radius;
    double w_max;
    double w_min;
    double c1;
    double c2;
    double v_max_frac;

    double penalty_dist;
    double penalty_map;

    char map_path[MAX_PATH_LEN];
    char out_prefix[MAX_PREFIX_LEN];
    unsigned int seed;
    int log_interval;
    int quiet;
} Config;

void config_set_defaults(Config *cfg);
void config_print(const Config *cfg);

#endif
