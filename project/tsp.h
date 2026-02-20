


#ifndef TSP_H
#define TSP_H

typedef struct {
    int n;          
    double **dist;  
} TSPInstance;


int tsp_load(const char *filename, TSPInstance *tsp);

// Free memory allocated for the instance.
void tsp_free(TSPInstance *tsp);

// Compute total tour length 
double tsp_tour_length(const TSPInstance *tsp, const int *perm);


double tsp_best_known(const char *filename);

#endif