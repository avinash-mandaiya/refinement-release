PROGRAM = full_dhd4
MAINFILE= refine_full
FILES.c = ${MAINFILE}.c motifproj.c mincost.c mapping_density.c
FILES.o = ${FILES.c:.c=.o}

CC      = gcc
CFLAGS  = -g -std=c11 -O3 -fopenmp -I/nfs/opt/lapack-3.12.1/include
C2FLAGS = -std=c11 -Wall -Wextra -Wpedantic -g -O3 -o -fopenmp -I/nfs/opt/lapack-3.12.1/include
LDFLAGS = -L/usr/lib64 -fopenmp
LDLIBS  = -llapacke -llapack -lblas -lfftw3 -lgfortran -lm


all: ${PROGRAM}

${PROGRAM}: ${FILES.o}
	${CC} -o $@ ${FILES.o} ${LDFLAGS} ${LDLIBS}

%.o: %.c
	${CC} ${CFLAGS} -c $< -o $@


${MAINFILE}.o: ${MAINFILE}.c ${FILES.h}
motifproj.o: motifproj.c ${FILES.h}
mincost.o: mincost.c ${FILES.h}

ProID           = 1AHO
NumSol          = 77
NumConform      = 2
id              = n2
beta            = 0.5
maxiter         = 5000
iterstride      = 10
stoperr         = 0.0000001
epsilon         = 0.0
bfactor_file    = refine_parms
crystal_file    = crystal_data_1AHO
metric_k	= 0.1
init_file       = n1.init
seed            = 0
filter_strength = 0.4

run: ${PROGRAM}
	$(addprefix ./,${PROGRAM}) ${ProID} ${NumSol} ${NumConform} ${id} ${beta} ${maxiter} ${iterstride} ${stoperr} ${epsilon} ${bfactor_file} ${crystal_file} ${metric_k} ${init_file} ${seed} ${filter_strength}

.PHONY: all run clean

clean:
	rm -f ${PROGRAM} 

