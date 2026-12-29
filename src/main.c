#include "config.h"
#include "map.h"
#include "pso.h"

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void config_set_defaults(Config *cfg) {
    memset(cfg, 0, sizeof(*cfg));

    cfg->area_x = 2000.0;
    cfg->area_y = 2000.0;
    cfg->num_turbines = 12;
    cfg->rotor_diameter = 80.0;
    cfg->min_dist_factor = 3.0;

    cfg->wind_speed = 10.0;
    cfg->wind_dir_deg = 0.0;

    cfg->ct = 0.8;
    cfg->wake_k = 0.075;
    cfg->rated_power_kw = 2000.0;
    cfg->cut_in_speed = 3.0;
    cfg->rated_speed = 12.0;

    cfg->swarm_size = 64;
    cfg->max_iters = 500;
    cfg->topology = TOPO_GBEST;
    cfg->ring_radius = 1;
    cfg->w_max = 0.9;
    cfg->w_min = 0.4;
    cfg->c1 = 1.49445;
    cfg->c2 = 1.49445;
    cfg->v_max_frac = 0.15;

    cfg->penalty_dist = 50.0;
    cfg->penalty_map = 50000.0;

    strncpy(cfg->map_path, "maps/default_map.txt", MAX_PATH_LEN - 1);
    strncpy(cfg->out_prefix, "run", MAX_PREFIX_LEN - 1);
    cfg->seed = 42u;
    cfg->log_interval = 10;
    cfg->quiet = 0;
}

void config_print(const Config *cfg) {
    printf("=== Configuratie WFLO PSO (C + MPI) ===\n");
    printf("  Parc: %.0f x %.0f m | Turbine: %d (D=%.0f m, d_min=%.0f m)\n",
           cfg->area_x, cfg->area_y, cfg->num_turbines,
           cfg->rotor_diameter, cfg->min_dist_factor * cfg->rotor_diameter);
    printf("  Vant: %.1f m/s, directie %.1f deg | Siaj Jensen: Ct=%.2f, k=%.3f\n",
           cfg->wind_speed, cfg->wind_dir_deg, cfg->ct, cfg->wake_k);
    printf("  PSO: topologie=%s (r=%d), S=%d, iters=%d, w=[%.2f->%.2f], c1=%.3f, c2=%.3f\n",
           (cfg->topology == TOPO_GBEST) ? "gbest" : "lbest",
           cfg->ring_radius, cfg->swarm_size, cfg->max_iters,
           cfg->w_max, cfg->w_min, cfg->c1, cfg->c2);
    printf("  Harta: %s | Seed: %u | Prefix iesire: results/%s_*\n",
           cfg->map_path, cfg->seed, cfg->out_prefix);
}

static void print_usage(const char *prog) {
    printf("Utilizare: mpirun -np <P> %s [optiuni]\n", prog);
    printf("Optiuni:\n");
    printf("  --topology gbest|lbest\n");
    printf("  --ring-radius <R>\n");
    printf("  --particles <S>\n");
    printf("  --iters <T>\n");
    printf("  --turbines <N>\n");
    printf("  --wind-speed <U>\n");
    printf("  --wind-dir <DEG>\n");
    printf("  --map <PATH>\n");
    printf("  --seed <SEED>\n");
    printf("  --log-interval <K>\n");
    printf("  --out <PREFIX>\n");
    printf("  --quiet\n");
    printf("  --help\n");
}

static int parse_args(int argc, char **argv, Config *cfg) {
    for(int i=1; i<argc; i++) {
        if(strcmp(argv[i], "--topology") == 0 && i+1 < argc) {
            i++;
            if(strcmp(argv[i], "gbest") == 0) cfg->topology = TOPO_GBEST;
            else if(strcmp(argv[i], "lbest") == 0) cfg->topology = TOPO_LBEST;
            else {
                fprintf(stderr, "Eroare: topologie necunoscuta '%s'\n", argv[i]);
                return -1;
            }
        } else if(strcmp(argv[i], "--ring-radius") == 0 && i+1 < argc) {
            cfg->ring_radius = atoi(argv[++i]);
        } else if(strcmp(argv[i], "--particles") == 0 && i+1 < argc) {
            cfg->swarm_size = atoi(argv[++i]);
        } else if(strcmp(argv[i], "--iters") == 0 && i+1 < argc) {
            cfg->max_iters = atoi(argv[++i]);
        } else if(strcmp(argv[i], "--turbines") == 0 && i+1 < argc) {
            cfg->num_turbines = atoi(argv[++i]);
        } else if(strcmp(argv[i], "--wind-speed") == 0 && i+1 < argc) {
            cfg->wind_speed = atof(argv[++i]);
        } else if(strcmp(argv[i], "--wind-dir") == 0 && i+1 < argc) {
            cfg->wind_dir_deg = atof(argv[++i]);
        } else if(strcmp(argv[i], "--map") == 0 && i+1 < argc) {
            strncpy(cfg->map_path, argv[++i], MAX_PATH_LEN - 1);
            cfg->map_path[MAX_PATH_LEN - 1] = '\0';
        } else if(strcmp(argv[i], "--seed") == 0 && i+1 < argc) {
            cfg->seed = (unsigned int)strtoul(argv[++i], NULL, 10);
        } else if(strcmp(argv[i], "--log-interval") == 0 && i+1 < argc) {
            cfg->log_interval = atoi(argv[++i]);
            if(cfg->log_interval < 1) cfg->log_interval = 1;
        } else if(strcmp(argv[i], "--out") == 0 && i+1 < argc) {
            strncpy(cfg->out_prefix, argv[++i], MAX_PREFIX_LEN - 1);
            cfg->out_prefix[MAX_PREFIX_LEN - 1] = '\0';
        } else if(strcmp(argv[i], "--quiet") == 0) {
            cfg->quiet = 1;
        } else if(strcmp(argv[i], "--help") == 0) {
            return 1;
        } else {
            fprintf(stderr, "eroare optiune necunoscuta '%s'\n", argv[i]);
            return -1;
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);

    int rank=0, size=1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    Config cfg;
    config_set_defaults(&cfg);

    int parse_status = parse_args(argc, argv, &cfg);
    if(parse_status != 0) {
        if(rank == 0 && parse_status > 0) print_usage(argv[0]);
        MPI_Finalize();
        return (parse_status > 0) ? 0 : 1;
    }

    TopoMap map = {0, 0, NULL};
    if(map_load(&map, cfg.map_path) != 0) {
        if(rank == 0)
            fprintf(stderr, "oprire nu am putut incarca harta '%s'.\n", cfg.map_path);
        MPI_Finalize();
        return 1;
    }

    if(rank == 0 && !cfg.quiet) {
        config_print(&cfg);
        printf("  Procese MPI active: %d \n\n", size);
    }

    PSOResult res;
    int status = pso_run_mpi(&cfg, &map, rank, size, &res);

    if(status == 0 && rank == 0) {
        if(cfg.quiet) {
            printf("topo=%s np=%d S=%d T=%d N=%d power_kw=%.2f eff=%.4f viol=%.2f obs=%d total_s=%.4f comp_s=%.4f comm_s=%.4f\n",
                   (cfg.topology == TOPO_GBEST) ? "gbest" : "lbest",
                   size, cfg.swarm_size, cfg.max_iters, cfg.num_turbines,
                   res.best_power_kw, res.best_efficiency, res.best_dist_violation,
                   res.best_obstacles, res.time_total, res.time_compute, res.time_comm);
        } else {
            printf("Rezultat final\n");
            printf("Fitness optim: %.2f\n", res.best_fitness);
            printf("Putere totala parc: %.2f kW (%.3f MW)\n", res.best_power_kw, res.best_power_kw / 1000.0);
            printf("Eficienta parc: %.2f%%\n", res.best_efficiency * 100.0);
            printf("Violare distanta min:%.2f m\n", res.best_dist_violation);
            printf("Turbine pe obstcol: %d\n", res.best_obstacles);
            printf("Timp total MPI: %.4f s (compute=%.4f s, comm=%.4f s)\n",
                   res.time_total, res.time_compute, res.time_comm);
            printf("Fisiere salvate: results/%s_{history.csv,layout.csv,summary.txt}\n",
                   cfg.out_prefix);
        }
    }

    map_free(&map);
    MPI_Finalize();
    return (status == 0) ? 0 : 1;
}
