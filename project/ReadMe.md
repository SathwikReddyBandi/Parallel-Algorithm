
1. Prerequisites
   - C compiler (gcc or clang)
   - OpenMPI installed and on PATH (provides `mpicc` and `mpirun`)
   - Python 3 (optional, only for CSV analysis)
   - TSPLIB files are under: `tsplib-master/` 

2. Build the code
   From the project root (where the Makefile is):

       make clean
       make

   This creates:
   - `tsp_serial`  (serial GA)
   - `tsp_mpi`     (MPI parallel GA)



3. Run all experiments at once (batch mode)
   From the project root:

        chmod +x run_all.sh
        ./run_all.sh

    This runs serial + parallel (P = 2, 4, 8) on:
    - berlin52, d198, pr439, pr1002

    and writes a CSV file:

       results.csv 
    And generate Analysis file which contains seedup and efficiency:

       analysis.csv

