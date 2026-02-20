// basic Genetic Algorithm structures and API

#ifndef GA_H
#define GA_H

#include "tsp.h"

typedef struct {
    int *perm;   
    double length;  // cached length
} Individual;

typedef struct {
    Individual *ind;
    int pop_size;
    int n;
} Population;

void ga_seed(int seed);

// allocate only structure 
int ga_population_alloc(Population *pop, int pop_size, int n);
void ga_population_free(Population *pop);

// initialize with random tours
void ga_init_random_population(Population *pop, const TSPInstance *tsp);

// run serial GA and return best found
void ga_run_serial(const TSPInstance *tsp,
                   int pop_size,
                   int generations,
                   double pcross,
                   double pmut,
                   int use_two_opt,
                   Individual *best_out);

#endif