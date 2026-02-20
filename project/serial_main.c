#include "tsp.h"
#include "ga.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define POP_SIZE     200
#define GENERATIONS  1000
#define PCROSS       0.8
#define PMUT         0.05
#define USE_TWO_OPT  1

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <tsp_file>\n", argv[0]);
        return 1;
    }

    const char *fname = argv[1];
    TSPInstance tsp;

    if (tsp_load(fname, &tsp) != 0) {
        fprintf(stderr, "Failed to load %s\n", fname);
        return 2;
    }

    printf("Loaded %s with %d cities\n", fname, tsp.n);

    ga_seed((int)time(NULL));

    Individual best;
    clock_t t0 = clock();
    ga_run_serial(&tsp, POP_SIZE, GENERATIONS, PCROSS, PMUT, USE_TWO_OPT, &best);
    clock_t t1 = clock();

    double secs = (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
    double opt = tsp_best_known(fname);

    printf("\n=== SERIAL RESULT ===\n");
    printf("Best tour length: %.2f\n", best.length);

    double err = 0.0;
    if (opt > 0.0) {
        err = (best.length - opt) / opt * 100.0;
        printf("Known best:      %.2f\n", opt);
        printf("Error:           %.2f %%\n", err);
    } else {
        printf("No known best stored for this instance.\n");
    }

    printf("CPU time:        %.3f seconds\n", secs);

    printf("RESULT,serial,%s,1,%.2f,%.2f,%.3f\n",
           fname,
           best.length,
           opt > 0.0 ? err : 0.0,
           secs);

    free(best.perm);
    tsp_free(&tsp);
    return 0;
}