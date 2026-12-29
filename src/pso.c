#include "pso.h"
#include "wake.h"

#include <float.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double rand_unit(unsigned int *state) {
    *state = (*state) * 1664525u + 1013904223u;
    return (double)(*state & 0x00FFFFFFu) / (double)0x01000000u;
}

typedef struct {
    double value;
    int rank;
} DoubleInt;

static double compute_swarm_diversity(const double *pos, int local_n, int total_n, int dim,
                                      double *c_local, double *c_global)
{
    for(int d=0; d<dim; d++) c_local[d] = 0.0;

    for(int p=0; p<local_n; p++) {
        for(int d=0; d<dim; d++) {
            c_local[d] += pos[p*dim + d];
        }
    }

    MPI_Allreduce(c_local, c_global, dim, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    for(int d=0; d<dim; d++) {
        c_global[d] /= (double)total_n;
    }

    double local_sum = 0.0;
    for(int p=0; p<local_n; p++) {
        double sq = 0.0;
        for(int d=0; d<dim; d++) {
            double diff = pos[p*dim + d] - c_global[d];
            sq += diff * diff;
        }
        local_sum += sqrt(sq);
    }

    double global_sum = 0.0;
    MPI_Reduce(&local_sum, &global_sum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    return global_sum / (double)total_n;
}

int pso_run_mpi(const Config *cfg, const TopoMap *map, int rank, int size, PSOResult *out_result) {
    int n_turb = cfg->num_turbines;
    int dim = 2 * n_turb;
    int total_particles = cfg->swarm_size;

    if(total_particles < size) {
        if(rank == 0)
            fprintf(stderr, "Eroare: swarm_size (%d) < nr procese (%d)\n", total_particles, size);
        return -1;
    }

    int base = total_particles / size;
    int rem = total_particles % size;
    int local_n = base + (rank < rem ? 1 : 0);
    int r = cfg->ring_radius;
    if(r < 1) r = 1;

    int use_halo = (cfg->topology == TOPO_LBEST && size > 1 && local_n >= r);
    int use_allgather_lbest = (cfg->topology == TOPO_LBEST && size > 1 && local_n < r);

    double *pos = (double *)malloc((size_t)local_n * dim * sizeof(double));
    double *vel = (double *)malloc((size_t)local_n * dim * sizeof(double));
    double *pbest_pos = (double *)malloc((size_t)local_n * dim * sizeof(double));
    double *pbest_fit = (double *)malloc((size_t)local_n * sizeof(double));

    double *gbest_pos = (double *)malloc((size_t)dim * sizeof(double));
    double gbest_fit = DBL_MAX;

    double *left_halo_pos = (double *)malloc((size_t)r * dim * sizeof(double));
    double *right_halo_pos = (double *)malloc((size_t)r * dim * sizeof(double));
    double *left_halo_fit = (double *)malloc((size_t)r * sizeof(double));
    double *right_halo_fit = (double *)malloc((size_t)r * sizeof(double));

    double *all_pbest_pos = NULL;
    double *all_pbest_fit = NULL;
    int *recv_counts_fit = NULL;
    int *displs_fit = NULL;
    int *recv_counts_pos = NULL;
    int *displs_pos = NULL;
    int global_offset = 0;

    if(use_allgather_lbest) {
        all_pbest_pos = (double *)malloc((size_t)total_particles * dim * sizeof(double));
        all_pbest_fit = (double *)malloc((size_t)total_particles * sizeof(double));
        recv_counts_fit = (int *)malloc((size_t)size * sizeof(int));
        displs_fit = (int *)malloc((size_t)size * sizeof(int));
        recv_counts_pos = (int *)malloc((size_t)size * sizeof(int));
        displs_pos = (int *)malloc((size_t)size * sizeof(int));
        int off = 0;
        for(int p=0; p<size; p++) {
            int cnt = base + (p < rem ? 1 : 0);
            recv_counts_fit[p] = cnt;
            displs_fit[p] = off;
            recv_counts_pos[p] = cnt * dim;
            displs_pos[p] = off * dim;
            if(p == rank) global_offset = off;
            off += cnt;
        }
    }

    double *centroid_local = (double *)malloc((size_t)dim * sizeof(double));
    double *centroid_global = (double *)malloc((size_t)dim * sizeof(double));

    if(!pos || !vel || !pbest_pos || !pbest_fit || !gbest_pos ||
       !left_halo_pos || !right_halo_pos || !left_halo_fit || !right_halo_fit ||
       !centroid_local || !centroid_global) {
        fprintf(stderr, "Rang %d: eroare alocare memorie\n", rank);
        return -1;
    }

    unsigned int rng = cfg->seed + (unsigned int)(rank * 10007 + 1);
    double vmax_x = cfg->v_max_frac * cfg->area_x;
    double vmax_y = cfg->v_max_frac * cfg->area_y;

    FILE *hist_fp = NULL;
    if(rank == 0 && cfg->out_prefix[0] != '\0') {
        char hist_path[512];
        snprintf(hist_path, sizeof(hist_path), "results/%s_history.csv", cfg->out_prefix);
        hist_fp = fopen(hist_path, "w");
        if(hist_fp) {
            fprintf(hist_fp, "iter,gbest_fitness,power_kw,efficiency,dist_violation,obstacles,diversity\n");
        }
    }

    MPI_Barrier(MPI_COMM_WORLD);
    double t_start_total = MPI_Wtime();
    double time_compute = 0.0;
    double time_comm = 0.0;

    double t0 = MPI_Wtime();
    for(int p=0; p<local_n; p++) {
        for(int i=0; i<n_turb; i++) {
            double x = rand_unit(&rng) * cfg->area_x;
            double y = rand_unit(&rng) * cfg->area_y;
            pos[p*dim + 2*i] = x;
            pos[p*dim + 2*i + 1] = y;

            vel[p*dim + 2*i] = (rand_unit(&rng) * 2.0 - 1.0) * (vmax_x * 0.25);
            vel[p*dim + 2*i + 1] = (rand_unit(&rng) * 2.0 - 1.0) * (vmax_y * 0.25);

            pbest_pos[p*dim + 2*i] = x;
            pbest_pos[p*dim + 2*i + 1] = y;
        }

        EvalResult ev;
        wake_evaluate_layout(cfg, map, &pos[p*dim], NULL, NULL, &ev);
        pbest_fit[p] = ev.fitness;
    }
    time_compute += MPI_Wtime() - t0;

    int left_rank = (rank - 1 + size) % size;
    int right_rank = (rank + 1) % size;

    for(int iter=0; iter<=cfg->max_iters; iter++) {
        double tc0 = MPI_Wtime();
        int best_local_idx = 0;
        double best_local_fit = pbest_fit[0];
        for(int p=1; p<local_n; p++) {
            if(pbest_fit[p] < best_local_fit) {
                best_local_fit = pbest_fit[p];
                best_local_idx = p;
            }
        }

        DoubleInt local_pair;
        local_pair.value = best_local_fit;
        local_pair.rank = rank;
        DoubleInt global_pair;
        MPI_Allreduce(&local_pair, &global_pair, 1, MPI_DOUBLE_INT, MPI_MINLOC, MPI_COMM_WORLD);

        if(global_pair.value < gbest_fit) {
            gbest_fit = global_pair.value;
            if(rank == global_pair.rank) {
                memcpy(gbest_pos, &pbest_pos[best_local_idx * dim], (size_t)dim * sizeof(double));
            }
            MPI_Bcast(gbest_pos, dim, MPI_DOUBLE, global_pair.rank, MPI_COMM_WORLD);
        }

        if(use_halo) {
            MPI_Sendrecv(&pbest_fit[0], r, MPI_DOUBLE, left_rank, 10,
                         right_halo_fit, r, MPI_DOUBLE, right_rank, 10,
                         MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Sendrecv(&pbest_pos[0], r * dim, MPI_DOUBLE, left_rank, 11,
                         right_halo_pos, r * dim, MPI_DOUBLE, right_rank, 11,
                         MPI_COMM_WORLD, MPI_STATUS_IGNORE);

            MPI_Sendrecv(&pbest_fit[local_n - r], r, MPI_DOUBLE, right_rank, 12,
                         left_halo_fit, r, MPI_DOUBLE, left_rank, 12,
                         MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Sendrecv(&pbest_pos[(local_n - r) * dim], r * dim, MPI_DOUBLE, right_rank, 13,
                         left_halo_pos, r * dim, MPI_DOUBLE, left_rank, 13,
                         MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        } else if(use_allgather_lbest) {
            MPI_Allgatherv(pbest_fit, local_n, MPI_DOUBLE,
                           all_pbest_fit, recv_counts_fit, displs_fit, MPI_DOUBLE, MPI_COMM_WORLD);
            MPI_Allgatherv(pbest_pos, local_n * dim, MPI_DOUBLE,
                           all_pbest_pos, recv_counts_pos, displs_pos, MPI_DOUBLE, MPI_COMM_WORLD);
        }
        time_comm += MPI_Wtime() - tc0;

        int should_log = 0;
        if((iter % cfg->log_interval == 0) || (iter == cfg->max_iters)) {
            should_log = 1;
        }
        if(cfg->quiet && iter != 0 && iter != cfg->max_iters) {
            should_log = 0;
        }
        if(should_log) {
            double diversity = compute_swarm_diversity(pos, local_n, total_particles, dim,
                                                       centroid_local, centroid_global);
            if(rank == 0 && hist_fp != NULL) {
                EvalResult gev;
                wake_evaluate_layout(cfg, map, gbest_pos, NULL, NULL, &gev);
                fprintf(hist_fp, "%d,%.4f,%.4f,%.6f,%.4f,%d,%.4f\n",
                        iter, gbest_fit, gev.total_power_kw, gev.efficiency,
                        gev.dist_violation, gev.obstacle_count, diversity);
            }
        }

        if(iter == cfg->max_iters) break;

        t0 = MPI_Wtime();
        double progress = (cfg->max_iters > 0) ? ((double)iter / (double)cfg->max_iters) : 1.0;
        double w = cfg->w_max - (cfg->w_max - cfg->w_min) * progress;

        for(int p=0; p<local_n; p++) {
            const double *nbest_pos = gbest_pos;
            if(cfg->topology == TOPO_LBEST) {
                double nbest_fit = pbest_fit[p];
                nbest_pos = &pbest_pos[p * dim];

                if(use_allgather_lbest) {
                    int g_idx = global_offset + p;
                    for(int delta=-r; delta<=r; delta++) {
                        int q = (g_idx + delta + total_particles) % total_particles;
                        if(all_pbest_fit[q] < nbest_fit) {
                            nbest_fit = all_pbest_fit[q];
                            nbest_pos = &all_pbest_pos[q * dim];
                        }
                    }
                } else {
                    for(int delta=-r; delta<=r; delta++) {
                        int q = p + delta;
                        if(q >= 0 && q < local_n) {
                            if(pbest_fit[q] < nbest_fit) {
                                nbest_fit = pbest_fit[q];
                                nbest_pos = &pbest_pos[q * dim];
                            }
                        } else if(size == 1) {
                            int qw = (q + local_n) % local_n;
                            if(pbest_fit[qw] < nbest_fit) {
                                nbest_fit = pbest_fit[qw];
                                nbest_pos = &pbest_pos[qw * dim];
                            }
                        } else if(q < 0) {
                            int h = r + q;
                            if(left_halo_fit[h] < nbest_fit) {
                                nbest_fit = left_halo_fit[h];
                                nbest_pos = &left_halo_pos[h * dim];
                            }
                        } else {
                            int h = q - local_n;
                            if(right_halo_fit[h] < nbest_fit) {
                                nbest_fit = right_halo_fit[h];
                                nbest_pos = &right_halo_pos[h * dim];
                            }
                        }
                    }
                }
            }

            double *xp = &pos[p * dim];
            double *vp = &vel[p * dim];
            const double *pbp = &pbest_pos[p * dim];

            for(int d=0; d<dim; d++) {
                double r1 = rand_unit(&rng);
                double r2 = rand_unit(&rng);

                double v_new = w * vp[d]
                             + cfg->c1 * r1 * (pbp[d] - xp[d])
                             + cfg->c2 * r2 * (nbest_pos[d] - xp[d]);

                double vmax = (d % 2 == 0) ? vmax_x : vmax_y;
                if(v_new > vmax) v_new = vmax;
                if(v_new < -vmax) v_new = -vmax;

                double x_new = xp[d] + v_new;

                double upper = (d % 2 == 0) ? cfg->area_x : cfg->area_y;
                if(x_new < 0.0) {
                    x_new = 0.0;
                    v_new = -0.5 * v_new;
                }
                if(x_new > upper) {
                    x_new = upper;
                    v_new = -0.5 * v_new;
                }

                vp[d] = v_new;
                xp[d] = x_new;
            }

            EvalResult ev;
            wake_evaluate_layout(cfg, map, xp, NULL, NULL, &ev);
            if(ev.fitness < pbest_fit[p]) {
                pbest_fit[p] = ev.fitness;
                memcpy(&pbest_pos[p * dim], xp, (size_t)dim * sizeof(double));
            }
        }
        time_compute += MPI_Wtime() - t0;
    }

    MPI_Barrier(MPI_COMM_WORLD);
    double time_total = MPI_Wtime() - t_start_total;

    double max_compute = 0.0, max_comm = 0.0;
    MPI_Reduce(&time_compute, &max_compute, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&time_comm, &max_comm, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    if(hist_fp) fclose(hist_fp);

    if(rank == 0) {
        double *speeds = (double *)malloc((size_t)n_turb * sizeof(double));
        double *powers = (double *)malloc((size_t)n_turb * sizeof(double));
        EvalResult final_ev;
        wake_evaluate_layout(cfg, map, gbest_pos, speeds, powers, &final_ev);

        if(out_result != NULL) {
            out_result->best_fitness = final_ev.fitness;
            out_result->best_power_kw = final_ev.total_power_kw;
            out_result->best_efficiency = final_ev.efficiency;
            out_result->best_dist_violation = final_ev.dist_violation;
            out_result->best_obstacles = final_ev.obstacle_count;
            out_result->time_total = time_total;
            out_result->time_compute = max_compute;
            out_result->time_comm = max_comm;
        }

        if(cfg->out_prefix[0] != '\0') {
            char layout_path[512];
            snprintf(layout_path, sizeof(layout_path), "results/%s_layout.csv", cfg->out_prefix);
            FILE *lfp = fopen(layout_path, "w");
            if(lfp) {
                fprintf(lfp, "id,x,y,effective_speed_ms,power_kw,in_obstacle\n");
                for(int i=0; i<n_turb; i++) {
                    double xi = gbest_pos[2*i];
                    double yi = gbest_pos[2*i + 1];
                    int obs = map_is_obstacle(map, xi, yi, cfg->area_x, cfg->area_y);
                    fprintf(lfp, "%d,%.4f,%.4f,%.4f,%.4f,%d\n",
                            i + 1, xi, yi, speeds[i], powers[i], obs);
                }
                fclose(lfp);
            }

            char sum_path[512];
            snprintf(sum_path, sizeof(sum_path), "results/%s_summary.txt", cfg->out_prefix);
            FILE *sfp = fopen(sum_path, "w");
            if(sfp) {
                fprintf(sfp, "topology=%s\n", (cfg->topology == TOPO_GBEST) ? "gbest" : "lbest");
                fprintf(sfp, "mpi_procs=%d\n", size);
                fprintf(sfp, "swarm_size=%d\n", cfg->swarm_size);
                fprintf(sfp, "max_iters=%d\n", cfg->max_iters);
                fprintf(sfp, "num_turbines=%d\n", cfg->num_turbines);
                fprintf(sfp, "map_path=%s\n", cfg->map_path);
                fprintf(sfp, "wind_speed=%.2f\n", cfg->wind_speed);
                fprintf(sfp, "wind_dir_deg=%.2f\n", cfg->wind_dir_deg);
                fprintf(sfp, "seed=%u\n", cfg->seed);
                fprintf(sfp, "best_fitness=%.6f\n", final_ev.fitness);
                fprintf(sfp, "power_kw=%.4f\n", final_ev.total_power_kw);
                fprintf(sfp, "efficiency=%.6f\n", final_ev.efficiency);
                fprintf(sfp, "dist_violation=%.4f\n", final_ev.dist_violation);
                fprintf(sfp, "obstacles=%d\n", final_ev.obstacle_count);
                fprintf(sfp, "time_total_s=%.6f\n", time_total);
                fprintf(sfp, "time_compute_s=%.6f\n", max_compute);
                fprintf(sfp, "time_comm_s=%.6f\n", max_comm);
                fclose(sfp);
            }
        }

        free(speeds);
        free(powers);
    }

    free(pos);
    free(vel);
    free(pbest_pos);
    free(pbest_fit);
    free(gbest_pos);
    free(left_halo_pos);
    free(right_halo_pos);
    free(left_halo_fit);
    free(right_halo_fit);
    free(all_pbest_pos);
    free(all_pbest_fit);
    free(recv_counts_fit);
    free(displs_fit);
    free(recv_counts_pos);
    free(displs_pos);
    free(centroid_local);
    free(centroid_global);

    return 0;
}
