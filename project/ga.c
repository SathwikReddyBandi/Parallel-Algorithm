// Genetic Algorithm implementation for TSP

#include "ga.h"
#include <stdlib.h>
#include <stdio.h>
#include <time.h>

// GA parameters defaults
#define TOURNAMENT_K 4

static double rand01(void) {
    return (double)rand() / (double)RAND_MAX;
}

void ga_seed(int seed) {
    srand(seed);
}

int ga_population_alloc(Population *pop, int pop_size, int n) {
    pop->pop_size = pop_size;
    pop->n = n;
    pop->ind = (Individual *)malloc(pop_size * sizeof(Individual));
    if (!pop->ind) return 1;
    for (int i = 0; i < pop_size; i++) {
        pop->ind[i].perm = (int *)malloc(n * sizeof(int));
        if (!pop->ind[i].perm) {
            for (int k = 0; k < i; k++) free(pop->ind[k].perm);
            free(pop->ind);
            return 2;
        }
        pop->ind[i].length = 0.0;
    }
    return 0;
}

void ga_population_free(Population *pop) {
    if (!pop || !pop->ind) return;
    for (int i = 0; i < pop->pop_size; i++) {
        free(pop->ind[i].perm);
    }
    free(pop->ind);
    pop->ind = NULL;
    pop->pop_size = 0;
    pop->n = 0;
}

static void random_permutation(int *perm, int n) {
    for (int i = 0; i < n; i++) perm[i] = i;
    for (int i = n - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        int tmp = perm[i];
        perm[i] = perm[j];
        perm[j] = tmp;
    }
}

void ga_init_random_population(Population *pop, const TSPInstance *tsp) {
    int n = tsp->n;
    for (int i = 0; i < pop->pop_size; i++) {
        random_permutation(pop->ind[i].perm, n);
        pop->ind[i].length = tsp_tour_length(tsp, pop->ind[i].perm);
    }
}

static void copy_individual(const Individual *src, Individual *dst, int n) {
    dst->length = src->length;
    for (int i = 0; i < n; i++) dst->perm[i] = src->perm[i];
}

static Individual *tournament_select(Population *pop) {
    int best_idx = rand() % pop->pop_size;
    for (int i = 1; i < TOURNAMENT_K; i++) {
        int idx = rand() % pop->pop_size;
        if (pop->ind[idx].length < pop->ind[best_idx].length)
            best_idx = idx;
    }
    return &pop->ind[best_idx];
}

// check if value is already in segment child[0..n-1]
static int contains(const int *child, int n, int val) {
    for (int i = 0; i < n; i++)
        if (child[i] == val) return 1;
    return 0;
}

static int index_of(const int *perm, int n, int val) {
    for (int i = 0; i < n; i++)
        if (perm[i] == val) return i;
    return -1;
}

// PMX crossover: p1, p2 -> child
static void pmx(const int *p1, const int *p2, int *child, int n) {
    for (int i = 0; i < n; i++) child[i] = -1;

    int c1 = rand() % n;
    int c2 = rand() % n;
    if (c1 > c2) { int t = c1; c1 = c2; c2 = t; }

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

// inversion mutation: reverse segment between i and j
static void mutate_inversion(int *perm, int n) {
    int i = rand() % n;
    int j = rand() % n;
    if (i > j) { int t = i; i = j; j = t; }

    while (i < j) {
        int tmp = perm[i];
        perm[i] = perm[j];
        perm[j] = tmp;
        i++; j--;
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
                // new tour = reverse segment [i..j]
                int a = perm[i - 1];
                int b = perm[i];
                int c = perm[j];
                int d = perm[j + 1];

                double before = tsp->dist[a][b] + tsp->dist[c][d];
                double after  = tsp->dist[a][c] + tsp->dist[b][d];

                if (after + 1e-9 < before) {
                    // apply inversion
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

// main GA loop
void ga_run_serial(const TSPInstance *tsp,
                   int pop_size,
                   int generations,
                   double pcross,
                   double pmut,
                   int use_two_opt,
                   Individual *best_out) {
    Population pop, new_pop;
    int n = tsp->n;

    if (ga_population_alloc(&pop, pop_size, n) ||
        ga_population_alloc(&new_pop, pop_size, n)) {
        fprintf(stderr, "Failed to allocate populations\n");
        return;
    }

    ga_init_random_population(&pop, tsp);

    // initialize best
    Individual best;
    best.perm = (int *)malloc(n * sizeof(int));
    best.length = pop.ind[0].length;
    for (int i = 0; i < n; i++) best.perm[i] = pop.ind[0].perm[i];

    for (int gen = 0; gen < generations; gen++) {
        // find current best
        for (int i = 0; i < pop.pop_size; i++) {
            if (pop.ind[i].length < best.length) {
                copy_individual(&pop.ind[i], &best, n);
            }
        }

        // elitism: copy best into slot 0 of new_pop
        copy_individual(&best, &new_pop.ind[0], n);
        int filled = 1;

        // create rest of new population
        while (filled < pop_size) {
            Individual *p1 = tournament_select(&pop);
            Individual *p2 = tournament_select(&pop);

            int remaining = pop_size - filled;

            if (rand01() < pcross && remaining >= 2) {
                // two children
                pmx(p1->perm, p2->perm, new_pop.ind[filled].perm, n);
                pmx(p2->perm, p1->perm, new_pop.ind[filled + 1].perm, n);

                if (rand01() < pmut) mutate_inversion(new_pop.ind[filled].perm, n);
                if (rand01() < pmut) mutate_inversion(new_pop.ind[filled + 1].perm, n);

                if (use_two_opt) {
                    two_opt(new_pop.ind[filled].perm, n, tsp);
                    two_opt(new_pop.ind[filled + 1].perm, n, tsp);
                }

                new_pop.ind[filled].length     = tsp_tour_length(tsp, new_pop.ind[filled].perm);
                new_pop.ind[filled + 1].length = tsp_tour_length(tsp, new_pop.ind[filled + 1].perm);

                filled += 2;
            } else {
                // single child: copy p1, maybe mutate
                copy_individual(p1, &new_pop.ind[filled], n);
                if (rand01() < pmut) {
                    mutate_inversion(new_pop.ind[filled].perm, n);
                    if (use_two_opt) {
                        two_opt(new_pop.ind[filled].perm, n, tsp);
                    }
                    new_pop.ind[filled].length = tsp_tour_length(tsp, new_pop.ind[filled].perm);
                }
                filled += 1;
            }
        }

        // swap pop/new_pop
        Population tmp = pop;
        pop = new_pop;
        new_pop = tmp;

        if ((gen + 1) % 100 == 0) {
            printf("Gen %d, best so far: %.2f\n", gen + 1, best.length);
        }
    }

    // one last best check
    for (int i = 0; i < pop.pop_size; i++) {
        if (pop.ind[i].length < best.length) {
            copy_individual(&pop.ind[i], &best, n);
        }
    }

    // copy to output
    best_out->perm = (int *)malloc(n * sizeof(int));
    best_out->length = best.length;
    for (int i = 0; i < n; i++) best_out->perm[i] = best.perm[i];

    free(best.perm);
    ga_population_free(&pop);
    ga_population_free(&new_pop);
}