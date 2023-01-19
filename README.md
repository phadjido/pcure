####
Description:
CURE (Clustering Using REpresentatives) data clustering algorithm,
parallelized using OpenMP directives

###
Authors:
Panagiotis E. Hadjidoukas (phadjido@cs.uoi.gr)
Laurent Amsaleg (Laurent.Amsaleg@irisa.fr)

###
Supported platforms:
Any platform with a C compiler that supports OpenMP

###
How to build the application:
1) Edit Makefile and set any flags
2) Run make

####
How to run the application:

cluster_omp.exe [options] <data file>

Simple Options
---------------
-k <int>: number of clusters						(default value: 1)
-p <int>: number of records						(required)
-d <int>: dimension of records						(required)

-b: read binary file							(disabled)

-y: swap bytes of read records from binary file				(disabled)

Advanced options
-----------------
-r <int>: number of representatives					(default value: 10)
-a <float>: shrinking factor						(default value: 0.3)

-n <int>: norm used							(default value: 2)
-s <int>: number of records in the data file that will be skipped	(default value: 0)

-f <string>: suffix added to the name of output file (e.g: <input filename>[.<suffix>].out)

-w <string>: stop after the initialization phase, writing the results to file with name <string>
-i <string>: load the data for the initialization phase from the file with name <string>


-u: enable pruning								(disabled)
-c: load centroids (the data file comes from a previous run of the program)	(disabled)
-x: output clustering results							(disabled)

-g: print intermediate debug information					(disabled)


Basic test
-------------------
*) $ ./cluster_omp.exe -k 4 -p 200 -d 2 -x  ex1.dat
   $ python plot_dat.py ex1.dat assign.177334.txt 

Simple examples
-------------------
*) $ cluster_omp.exe -k 4 -p 200 -d 2 ex1.dat

*) $ cluster_omp.exe -k 1000 -p 5000 -d 24 -b data.bin

More advanced examples
---------------------
*) $ cluster_omp.exe -k 1000 -p 10000 -d 24 -f 10K_1K -u -x -b data.bin

*) $ cluster_omp.exe -k 4 -p 100 -d 2 -s 100 ex1.dat


*) $ cluster_omp.exe -k 40 -p 200 -d 2 -f v1 ex1.dat
   $ cluster_omp.exe -k 4 -p 40 -d 2 -f v2 ex1.dat.v1.out 
   
*) $ cluster_omp.exe -p 200 -d 2 -w ex1.dat.nnb_200 ex1.dat
   $ cluster_omp.exe -k 4 -p 200 -d 2 -i ex1.dat.nnb_200 ex1.dat


###
Old contents of this file:

> 0. I have modified an existing hierarchical clustering code and followed
>    the CURE paper as closely as possible.  Please let me know (han@cs.umn.edu) 
>    if you find any bugs in the code.  
> 
> 1. First part of the input file (ex1.dat) is shown below.  Each row corresponds
>    to (x,y) coordinates of a data point.
> 
> 40.678 63.9831
> 41.4301 64.8066
> 41.3468 63.8069
> 42.3465 63.7236
> 41.93 62.9738
> 40.7637 62.8905
> 
> 2. You compile and run the code as follows:
> 
> % cluster -k 2 -a 0.1 -r 10 ex1.dat
> 
>     Note that -k option is for the number of clusters, -a is for alpha 
>     parameter of CURE, and -r is the number of representative points of
>     the cluster.
> 
>     The above run will generate 2 clusters with alpha 0.1 and the number
>     of representative points 10.
> 
> 3. This will generate ex1.dat-partition file like following (note that this
>    is not an output from the real run):
> 
> 0
> 0
> 1
> 1
> 1
> 0
> 
>     The first 2 data points and the last data point belongs to cluster 0 and
>     the remaining 3 data points belong to cluster 1.
