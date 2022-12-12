D ?= 2
KNN ?= 10
KNC ?= 2
TOT = 100
TRA = 100
QUE = 10

# Artificial
#TOT=101000
#TRA=100000
#QUE=1000

# Artificial (smaller)
# D = 8
# TOT=41000
# TRA=40000
# QUE=1000

# Irisa
#D=128
#TOT=10100
#TRA=10000
#QUE=  100

# Panos12
#D=4
#TOT=7979
#TRA=7879
#QUE=100

CFLAGS  = -DPROBDIM=$D -DNNBS=$(KNN) -DTOTALELEMS=$(TOT) -DTRAINELEMS=$(TRA) -DQUERYELEMS=$(QUE) -DA1=2.0 -DA2=1.0 -DNNCS=$(KNC)
CFLAGS += -DSURROGATES
CFLAGS += -DCOUNT_HITS

# GSL
# GSLROOT=${HOME}/usr/gsl
# CFLAGS  += -I${GSLROOT}/include
# LDFLAGS += -L${GSLROOT}/lib -lgsl -lgslcblas -lm

# QHULL
# CFLAGS += -I${HOME}/usr/qhull/include/libqhull
# LDFLAGS += -L${HOME}/usr/qhull/lib -lqhullstatic


##########################################
#
# Select compiler
#

#CC = icc
#CC = suncc
CC = gcc-12
#CC = omcc
#CC = ompicc
#CC = nompicc
#CC = pgcc
#CC = mcc
#CC = openuh


##########################################
# Compiler options
#
EXT = gcc

ifeq ($(CC), icc)
CFLAGS += -O3 -openmp
LDFLAGS += -openmp #-static
EXT = icc
endif

ifeq ($(CC), suncc)
CLOCKFLAG = -DGTODCLOCK
CFLAGS += -fast -xopenmp=parallel
LDFLAGS += -fast -xopenmp=parallel
EXT = suncc
endif

ifeq ($(CC), gcc)
CFLAGS += -g -ggdb
CFLAGS += -O3 -fopenmp
LDFLAGS += -fopenmp
ABI ?= 64
ifeq ($(ABI), 32)
CFLAGS +=  -m32 -malign-double
LDFLAGS += -m32
endif
EXT = $(CC).$(ABI)
endif

ifeq ($(CC), omcc)
OMNICONF ?= mutex-pthread
#OMNICONF ?= spin-pthread
CFLAGS += -O3 -malign-double -omniconfig=$(OMNICONF)
LDFLAGS += -omniconfig=$(OMNICONF) #-static
EXT = omcc.$(OMNICONF)
endif

ifeq ($(CC), ompicc)
#ORT ?= pthreads
#ORT = pthreads1
#ORT = marcel
ORT ?= psthreads
CFLAGS += -O3  --ort=$(ORT)
#-malign-double 
ifeq ($(ORT), pthreads)
CFLAGS += -DORTPOSIX
endif
LDFLAGS += --ort=$(ORT) #-static
EXT = ompi.$(ORT)
endif

ifeq ($(CC), pgcc)
CFLAGS += -O3 -mp
LDFLAGS += -mp
EXT = pgcc
endif

ifeq ($(CC), mcc)
CFLAGS =  -O -D_MCC_ --variable=nanos_new_interface:1 --cc=gcc -Wn,-O3,-malign-double
LDFLAGS += -O -D_MCC_ --variable=nanos_new_interface:1 --cc=gcc -Wn,-O3,-malign-double
EXT = mcc
endif

ifeq ($(CC), openuh)
CFLAGS = -D_OPENUH_ -O3 
LDFLAGS += -D_OPENUH_ -O3 
EXT = openuh
endif

#
#

# GSL
# GSLROOT=${HOME}/usr/gsl
# CFLAGS	+= -I${GSLROOT}/include
# LDFLAGS	+= -L${GSLROOT}/lib -lgsl -lgslcblas -lm

LDFLAGS	+= -lm


##########################################
# Compilation Rules
# 

OBJ ?= o

PROG_OMP	= cluster_omp.$(EXT).exe
HDRS_OMP	= alloc.h cluster.h
SRCS_OMP	= alloc.c cluster_omp.c
OBJS_OMP	= alloc.$(OBJ) cluster_omp.$(OBJ) 

all: assign.exe $(PROG_OMP) 
#all: $(PROG_OMP) 

$(PROG_OMP):	$(OBJS_OMP) 
	$(CC) $(CFLAGS) -o $(PROG_OMP) $(OBJS_OMP) $(LDFLAGS)
	ln -sf $(PROG_OMP) cluster_omp.exe
	rm -f *.$(OBJ)

assign.exe: assign.$(OBJ) alloc.$(OBJ)
	$(CC) $(CFLAGS) -o assign.exe assign.$(OBJ) alloc.$(OBJ)  $(LDFLAGS)

alloc.$(OBJ): alloc.c $(HDRS_OMP)
error.$(OBJ): error.c $(HDRS_OMP)
cluster_omp.$(OBJ): cluster_omp.c $(HDRS_OMP)
assign.$(OBJ): assign.c 


# Makefile rules

.c.$(OBJ):
	${CC} ${CFLAGS}  -c $*.c 

 
# 

clean:
	rm -f *.$(OBJ)

cleanall:
	rm -f *exe *.$(OBJ) *.out

clear:
	rm -f *.out


# example
# ./cluster_omp.exe -k 10 -m 100  -r 1 -a 1.0 -x  -p 1000  -d 128  dataset.dat
