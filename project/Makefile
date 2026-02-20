CC    = cc       
MPICC = mpicc
CFLAGS = -O2 -Wall
LDFLAGS = -lm

SRC_COMMON = tsp.c ga.c tsp.h ga.h

all: tsp_serial tsp_mpi

tsp_serial: serial_main.c $(SRC_COMMON)
	$(CC) $(CFLAGS) -o $@ serial_main.c tsp.c ga.c $(LDFLAGS)

tsp_mpi: parallel_main.c $(SRC_COMMON)
	$(MPICC) $(CFLAGS) -o $@ parallel_main.c tsp.c ga.c $(LDFLAGS)

clean:
	rm -f tsp_serial tsp_mpi *.o