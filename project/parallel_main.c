#include "tsp.h"
#include "ga.h"
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define POP_TOTAL     200     // total population across all ranks
#define GENERATIONS   1000
#define PCROSS        0.8
#define PMUT          0.05
#define USE_TWO_OPT   1
#define MIGRATION_INT 50      // generations between migrations


#define TOURNAMENT_K 4

// Helper functions

static void copy_individual(const Individual *src, Individual *dst, int n) {
    dst->length = src->length;
    for (int i = 0; i < n; i++) {
        dst->perm[i] = src->perm[i];
    }
}

static Individual *tournament_select(Population *pop) {
    int best_idx = rand() % pop->pop_size;
    for (int i = 1; i < TOURNAMENT_K; i++) {
        int idx = rand() % pop->pop_size;
        if (pop->ind[idx].length < pop->ind[best_idx].length) {
            best_idx = idx;
        }
    }
    return &pop->ind[best_idx];
}

static int contains(const int *arr, int n, int val) {
    for (int i = 0; i < n; i++) {
        if (arr[i] == val) return 1;
    }
    return 0;
}

static int index_of(const int *arr, int n, int val) {
    for (int i = 0; i < n; i++) {
        if (arr[i] == val) return i;
    }
    return -1;
}

// PMX crossover: p1, p2 -> child
static void pmx(const int *p1, const int *p2, int *child, int n) {
    for (int i = 0; i < n; i++) child[i] = -1;

    int c1 = rand() % n;
    int c2 = rand() % n;
    if (c1 > c2) {
        int t = c1; c1 = c2; c2 = t;
    }

    // copy middle from p1
    for (int i = c1; i <= c2; i++) {
        child[i] = p1[i];
    }

    // map values from p2
    for (int i = c1; i <= c2; i++) {
        int val2 = p2[i];
        if (!contains(child, n, val2)) {
            int pos = i;
            while (c1 <= pos && pos <= c2) {
                int val1 = p1[pos];
                pos = index_of(p2, n, val1);
            }
            child[pos] = val2;
        }
    }

    // fill remaining from p2
    for (int i = 0; i < n; i++) {
        if (child[i] == -1) child[i] = p2[i];
    }
}

// inversion mutation: reverse a random segment
static void mutate_inversion(int *perm, int n) {
    int i = rand() % n;
    int j = rand() % n;
    if (i > j) {
        int t = i; i = j; j = t;
    }

    while (i < j) {
        int tmp = perm[i];
        perm[i] = perm[j];
        perm[j] = tmp;
        i++;
        j--;
    }
}

// simple 2-opt local search
static void two_opt(int *perm, int n, const TSPInstance *tsp) {
    int improved = 1;
    double best_len = tsp_tour_length(tsp, perm); 

    while (improved) {
        improved = 0;
        for (int i = 1; i < n - 2; i++) {
            for (int j = i + 1; j < n - 1; j++) {
                int a = perm[i - 1];
                int b = perm[i];
                int c = perm[j];
                int d = perm[j + 1];

                double before = tsp->dist[a][b] + tsp->dist[c][d];
                double after  = tsp->dist[a][c] + tsp->dist[b][d];

                if (after + 1e-9 < before) {
                    int x = i, y = j;
                    while (x < y) {
                        int tmp = perm[x];
                        perm[x] = perm[y];
                        perm[y] = tmp;
                        x++; y--;
                    }
                    best_len += (after - before);
                    improved = 1;
                }
            }
        }
    }
}


// replace worst individual in a population with a given tour
static void replace_worst(Population *pop, const int *perm, double length) {
    int worst_idx = 0;
    for (int i = 1; i < pop->pop_size; i++) {
        if (pop->ind[i].length > pop->ind[worst_idx].length) {
            worst_idx = i;
        }
    }
    for (int i = 0; i < pop->n; i++) {
        pop->ind[worst_idx].perm[i] = perm[i];
    }
    pop->ind[worst_idx].length = length;
}

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);

    int world_size, world_rank;
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);

    if (argc < 2) {
        if (world_rank == 0) {
            fprintf(stderr, "Usage: %s <tsp_file>\n", argv[0]);
        }
        MPI_Finalize();
        return 1;
    }

    const char *fname = argv[1];

    // All ranks load the same TSP instance
    TSPInstance tsp;
    if (tsp_load(fname, &tsp) != 0) {
        if (world_rank == 0) {
            fprintf(stderr, "Rank %d failed to load %s\n", world_rank, fname);
        }
        MPI_Finalize();
        return 2;
    }

    if (world_rank == 0) {
        printf("Loaded %s with %d cities, world_size=%d\n",
               fname, tsp.n, world_size);
    }

    // Split total population across ranks
    int base  = POP_TOTAL / world_size;
    int extra = POP_TOTAL % world_size;
    int local_pop_size = base + (world_rank < extra ? 1 : 0);

    if (local_pop_size == 0) {
        if (world_rank == 0) {
            fprintf(stderr, "Too many processes for POP_TOTAL=%d\n", POP_TOTAL);
        }
        MPI_Finalize();
        return 3;
    }

    // Seed RNG differently on each rank
    ga_seed((int)time(NULL) + world_rank * 1234);

    Population pop, new_pop;
    if (ga_population_alloc(&pop, local_pop_size, tsp.n) ||
        ga_population_alloc(&new_pop, local_pop_size, tsp.n)) {
        if (world_rank == 0) {
            fprintf(stderr, "Allocation failed\n");
        }
        MPI_Finalize();
        return 4;
    }

    ga_init_random_population(&pop, &tsp);

    Individual local_best;
    local_best.perm = (int *)malloc(tsp.n * sizeof(int));
    local_best.length = pop.ind[0].length;
    for (int i = 0; i < tsp.n; i++) {
        local_best.perm[i] = pop.ind[0].perm[i];
    }

    double t0 = MPI_Wtime();

    for (int gen = 0; gen < GENERATIONS; gen++) {
        // Find local best
        for (int i = 0; i < pop.pop_size; i++) {
            if (pop.ind[i].length < local_best.length) {
                local_best.length = pop.ind[i].length;
                for (int k = 0; k < tsp.n; k++) {
                    local_best.perm[k] = pop.ind[i].perm[k];
                }
            }
        }

        // Elitism: keep best as first in new population
        copy_individual(&local_best, &new_pop.ind[0], tsp.n);
        int filled = 1;

        while (filled < pop.pop_size) {
            Individual *p1 = tournament_select(&pop);
            Individual *p2 = tournament_select(&pop);
            int remaining = pop.pop_size - filled;

            if (((double)rand() / RAND_MAX) < PCROSS && remaining >= 2) {
                // Two children
                pmx(p1->perm, p2->perm, new_pop.ind[filled].perm, tsp.n);
                pmx(p2->perm, p1->perm, new_pop.ind[filled + 1].perm, tsp.n);

                if (((double)rand() / RAND_MAX) < PMUT) {
                    mutate_inversion(new_pop.ind[filled].perm, tsp.n);
                }
                if (((double)rand() / RAND_MAX) < PMUT) {
                    mutate_inversion(new_pop.ind[filled + 1].perm, tsp.n);
                }

                if (USE_TWO_OPT) {
                    two_opt(new_pop.ind[filled].perm, tsp.n, &tsp);
                    two_opt(new_pop.ind[filled + 1].perm, tsp.n, &tsp);
                }

                new_pop.ind[filled].length =
                    tsp_tour_length(&tsp, new_pop.ind[filled].perm);
                new_pop.ind[filled + 1].length =
                    tsp_tour_length(&tsp, new_pop.ind[filled + 1].perm);

                filled += 2;
            } else {
                // One child
                copy_individual(p1, &new_pop.ind[filled], tsp.n);
                if (((double)rand() / RAND_MAX) < PMUT) {
                    mutate_inversion(new_pop.ind[filled].perm, tsp.n);
                    if (USE_TWO_OPT) {
                        two_opt(new_pop.ind[filled].perm, tsp.n, &tsp);
                    }
                    new_pop.ind[filled].length =
                        tsp_tour_length(&tsp, new_pop.ind[filled].perm);
                }
                filled++;
            }
        }

        // Swap populations
        Population tmp = pop;
        pop = new_pop;
        new_pop = tmp;

        // Migration every MIGRATION_INT generations
        if ((gen + 1) % MIGRATION_INT == 0) {
            // Find local best in this population
            double best_len = pop.ind[0].length;
            int best_idx = 0;
            for (int i = 1; i < pop.pop_size; i++) {
                if (pop.ind[i].length < best_len) {
                    best_len = pop.ind[i].length;
                    best_idx = i;
                }
            }

            struct {
                double val;
                int    rank;
            } local, global;

            local.val  = best_len;
            local.rank = world_rank;

            MPI_Allreduce(&local, &global, 1, MPI_DOUBLE_INT,
                          MPI_MINLOC, MPI_COMM_WORLD);

            // Broadcast best tour from that rank
            int *best_perm_buf = (int *)malloc(tsp.n * sizeof(int));
            if (world_rank == global.rank) {
                for (int i = 0; i < tsp.n; i++) {
                    best_perm_buf[i] = pop.ind[best_idx].perm[i];
                }
            }

            MPI_Bcast(best_perm_buf, tsp.n, MPI_INT, global.rank,
                      MPI_COMM_WORLD);

            // Replace worst on each rank with global best
            replace_worst(&pop, best_perm_buf, global.val);
            free(best_perm_buf);
        }
    }

    double t1 = MPI_Wtime();
    double local_time = t1 - t0;
    double max_time = 0.0;

    // Wall-clock time is the max of all ranks
    MPI_Reduce(&local_time, &max_time, 1, MPI_DOUBLE,
               MPI_MAX, 0, MPI_COMM_WORLD);

    // Final global best
    double best_len = pop.ind[0].length;
    for (int i = 1; i < pop.pop_size; i++) {
        if (pop.ind[i].length < best_len) {
            best_len = pop.ind[i].length;
        }
    }

    struct {
        double val;
        int    rank;
    } local2, global2;

    local2.val  = best_len;
    local2.rank = world_rank;

    MPI_Allreduce(&local2, &global2, 1, MPI_DOUBLE_INT,
                  MPI_MINLOC, MPI_COMM_WORLD);

    int *best_global_perm = (int *)malloc(tsp.n * sizeof(int));
    if (world_rank == global2.rank) {
        int idx = 0;
        for (int i = 0; i < pop.pop_size; i++) {
            if (pop.ind[i].length == global2.val) {
                idx = i;
                break;
            }
        }
        for (int i = 0; i < tsp.n; i++) {
            best_global_perm[i] = pop.ind[idx].perm[i];
        }
    }

    // Broadcast final best tour so rank 0 can print if it doesn't own it
    MPI_Bcast(best_global_perm, tsp.n, MPI_INT, global2.rank, MPI_COMM_WORLD);

    if (world_rank == 0) {
        double opt = tsp_best_known(fname);
        printf("\n=== PARALLEL RESULT (P=%d) ===\n", world_size);
        printf("Best tour length: %.2f\n", global2.val);
        double err = 0.0;
        if (opt > 0.0) {
            err = (global2.val - opt) / opt * 100.0;
            printf("Known best:      %.2f\n", opt);
            printf("Error:           %.2f %%\n", err);
        } else {
            printf("No known best stored for this instance.\n");
        }
        printf("Max wall time:   %.3f seconds\n", max_time);

        printf("RESULT,parallel,%s,%d,%.2f,%.2f,%.3f\n",
               fname,
               world_size,
               global2.val,
               opt > 0.0 ? err : 0.0,
               max_time);
    }

    free(best_global_perm);
    free(local_best.perm);
    ga_population_free(&pop);
    ga_population_free(&new_pop);
    tsp_free(&tsp);

    MPI_Finalize();
    return 0;
}