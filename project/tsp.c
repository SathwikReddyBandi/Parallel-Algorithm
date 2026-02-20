// simple TSPLIB EUC_2D loader

#include "tsp.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static double **alloc_matrix(int n) {
    double **m = (double **)malloc(n * sizeof(double *));
    if (!m) return NULL;
    for (int i = 0; i < n; i++) {
        m[i] = (double *)malloc(n * sizeof(double));
        if (!m[i]) {
            for (int k = 0; k < i; k++) free(m[k]);
            free(m);
            return NULL;
        }
    }
    return m;
}

int tsp_load(const char *filename, TSPInstance *tsp) {
    FILE *f = fopen(filename, "r");
    if (!f) {
        perror("fopen");
        return 1;
    }

    char line[256];
    int n = -1;
    int in_coords = 0;

    // First pass: find DIMENSION and NODE_COORD_SECTION
    while (fgets(line, sizeof(line), f)) {
        if (sscanf(line, "DIMENSION : %d", &n) == 1) continue;
        if (sscanf(line, "DIMENSION:%d", &n) == 1) continue;
        if (strstr(line, "NODE_COORD_SECTION")) {
            in_coords = 1;
            break;
        }
    }

    if (!in_coords || n <= 0) {
        fprintf(stderr, "Error parsing %s (no DIMENSION/NODE_COORD_SECTION)\n", filename);
        fclose(f);
        return 2;
    }

    double *x = (double *)malloc(n * sizeof(double));
    double *y = (double *)malloc(n * sizeof(double));
    if (!x || !y) {
        fprintf(stderr, "Out of memory\n");
        fclose(f);
        free(x); free(y);
        return 3;
    }

    // Read coordinates
    for (int i = 0; i < n; i++) {
        int idx;
        if (fscanf(f, "%d %lf %lf", &idx, &x[i], &y[i]) != 3) {
            fprintf(stderr, "Error reading coordinates at line %d\n", i + 1);
            fclose(f);
            free(x); free(y);
            return 4;
        }
    }

    fclose(f);

    // Build distance matrix
    double **dist = alloc_matrix(n);
    if (!dist) {
        fprintf(stderr, "Out of memory for distance matrix\n");
        free(x); free(y);
        return 5;
    }

    for (int i = 0; i < n; i++) {
        dist[i][i] = 0.0;
        for (int j = i + 1; j < n; j++) {
            double dx = x[i] - x[j];
            double dy = y[i] - y[j];
            double d = sqrt(dx * dx + dy * dy); // Euclidean
            dist[i][j] = dist[j][i] = d;
        }
    }

    free(x); free(y);

    tsp->n = n;
    tsp->dist = dist;
    return 0;
}

void tsp_free(TSPInstance *tsp) {
    if (!tsp || !tsp->dist) return;
    for (int i = 0; i < tsp->n; i++) {
        free(tsp->dist[i]);
    }
    free(tsp->dist);
    tsp->dist = NULL;
    tsp->n = 0;
}

double tsp_tour_length(const TSPInstance *tsp, const int *perm) {
    double total = 0.0;
    int n = tsp->n;
    for (int i = 0; i < n - 1; i++) {
        int a = perm[i];
        int b = perm[i + 1];
        total += tsp->dist[a][b];
    }
    // return to start
    total += tsp->dist[perm[n - 1]][perm[0]];
    return total;
}

double tsp_best_known(const char *filename) {
    if (strstr(filename, "berlin52") != NULL) return 7542.0;
    if (strstr(filename, "d198") != NULL)     return 15780.0;
    if (strstr(filename, "pr439") != NULL)    return 107217.0;
    if (strstr(filename, "pr1002") != NULL)   return 259045.0;
    return 0.0;
}