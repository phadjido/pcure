D ?= 2
KNN ?= 10
KNC ?= 2
QUE = 10

CFLAGS  = -DPROBDIM=$D -DNNBS=$(KNN) -DQUERYELEMS=$(QUE) -DNNCS=$(KNC)
# CFLAGS += -DSURROGATES

CC = gcc
CFLAGS += -g -ggdb # -O3 # -fopenmp
LDFLAGS += -lm # -fopenmp


##########################################
# Compilation Rules
#

PROG_OMP	= cluster_omp.exe
HDRS_OMP	= alloc.h cluster.h
SRCS_OMP	= alloc.c cluster_omp.c evaluate.c
OBJS_OMP	= alloc.o cluster_omp.o evaluate.o

all: $(PROG_OMP)

$(PROG_OMP):	$(OBJS_OMP)
	$(CC) $(CFLAGS) -o $(PROG_OMP) $(OBJS_OMP) $(LDFLAGS)
	rm -f *.o

assign.exe: assign.o alloc.o
	$(CC) $(CFLAGS) -o assign.exe assign.o alloc.o  $(LDFLAGS)

alloc.o: alloc.c $(HDRS_OMP)
evaluate.o: evaluate.c
cluster_omp.o: cluster_omp.c $(HDRS_OMP)
assign.o: assign.c


# Makefile rules

.c.o:
	${CC} ${CFLAGS}  -c $*.c

clean:
	rm -f *.o

cleanall:
	rm -f *exe *.o *.out assign.*.txt

clear:
	rm -f *.out


# Example:
# ./cluster_omp.exe -k 4 -p 200 -d 2 -x  ex1.dat
# python plot_dat.py ex1.dat assign.<177334>.txt

