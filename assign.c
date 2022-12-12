/*
  PCURE: Parallel Data Clustering Algorithm
  == Copyright (C) 2004,2007 P.E.Hadjidoukas, L. Amsaleg
  == Department of Computer Science, University of Ioannina
  == IRISA/INRIA Renness, France

  This file is part of PCURE.

  PCURE is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2 of the License, or
  (at your option) any later version.

  PCURE is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with PCURE; if not, write to the Free Software
  Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
*/

//#define PARALLEL_PRUNING
//#define ADD_RAND_NOISE

#define NESTED_PARALLELISM

/*#define READ_BINARY_FILE*/

#ifdef READ_BINARY_FILE
/*#define SHIFT_FACTOR	100.0*/
#ifndef SHIFT_FACTOR
#define SHIFT_FACTOR	0.0
#endif
#else
#define SHIFT_FACTOR	0.0
#endif

#define FIRST_READ_LPAT	0
#include <limits.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#ifndef WIN32
#include <unistd.h>
#include <sys/types.h>
#include <sys/time.h>
#else
#include "getopt.h"
#endif

#include "alloc.h"
#include "error.h"
#include "cluster.h"
#include "func.c"

typedef double my_time_t;

double my_gettime(void)
{
#if 0
	return (my_time_t) omp_get_wtime();
#else
	struct timeval tv;
	gettimeofday(&tv, 0);
	return (double) (tv.tv_sec+tv.tv_usec/1000000.0);
#endif
}



#define NONE (-2)

#define BUFSIZE 256

#ifndef MAXFLOAT
#define     MAXFLOAT        ((double)3.40282346638528860e+38)
#endif

static double distance(DATATYPE *pat1, DATATYPE *pat2, int lpat);
static double root(double dist);
static double cure_distance(struct BTree *x, struct BTree *y, int lpat);
void print_rep_points(FILE *f, struct BTree *item, int cno, int lpat);
void print_results(FILE *f, struct BTree *item, int npat, int lpat);
void cluster(DATATYPE **pattern, DATATYPE **means, DATATYPE **rep, int **pats, int lpat, int npat);
int read_pattern(FILE *Pfile, DATATYPE ***patternP, int lpattern, int npattern);
int read_centroids_pattern(FILE *Pfile, DATATYPE ***patternP, DATATYPE ***repP, int ***patsP, int lpattern, int *pcsize);
void assign(struct BTree *item, DATATYPE **pattern, int lpat, int npat, int startpat, int endpat);

static char buffer[BUFSIZE];		/* temporary string read buffer */

char   *program;			/* program name */

static int dflag = 0;			/* print distances */

static int width = 0;			/* width of ASCII tree representation */

static int norm = 2;			/* which l-norm to use for distance metric */

static int csize = 0; 			/* number of clusters */
static int rsize = 10; 			/* number of rep points in a cluster */
static DATATYPE alpha = 0.3;		/* shrinking factor alpha */
static DATATYPE one_minus_alpha_rev;	/* unshrinking factor 1/(1-a) */

static int threads = 1;
static int prune_clusters = 0;
static int skip_patterns = 0;
static int real_lpat = 0;
static int load_centroids = 0;
static int print_clusters = 0;
static int size_limit = INT_MAX;

static int input_nnbs = 0;
static int output_nnbs = 0;

static int read_binary_file = 0;

static int swap_bytes = 0;

static char nnb_inp_fname[80];
static char nnb_out_fname[80];

struct BTree *merge_tmp_item = NULL;
int *centroid_size;
int *centroid_rsize;
struct BTree *g_item = NULL;

static void
usage()
{
	printf(
	   "usage: %s  [-n norm] [-k no-cluster] [-r rep-size] [-a alpha] [-p records] [-d dimension] [-c] [-u] [-s skip_patterns] [-f suffix] [-x] [-b] [-y] [vectorfile [namesfile]]\n", program);
	   
	exit(2);
}

FILE   *fp, *pfile, *outfp;
char    infname[80], outfname[80];
char	cl_infname[80];
FILE	*cl_fp;

double *ydata;

void my_main(argc, argv)
    int     argc;
    char   *argv[];
{
    FILE   *fp, *pfile;
    char   *efile = NULL;
    char   *comps = NULL;
    DATATYPE **pattern = NULL;
    DATATYPE **rep = NULL;
    DATATYPE **means = NULL;
    int	    **pats = NULL;
    int     lpat, npat;
    int	   has_suffix = 0;
    char   suffix[40];

    int     opt;
    extern char *optarg;
    extern int optind;

        

    int i;

    /* who are we ? */
    if ((program = strrchr(argv[0], '/')) == NULL)
	program = argv[0];
    else
	program += 1;

    while ((opt = getopt(argc, argv, "n:k:a:r:d:l:p:m:t:s:f:ucxgw:i:bye:")) != -1) {
	switch (opt) {
	case 'n':
	    if (sscanf(optarg, "%d", &norm) != 1 || norm < 0)
		usage();
	    break;
	case 'k':
	    if (sscanf(optarg, "%d", &csize) != 1 || csize < 0)
		usage();
	    break;
	case 'a':
	    printf("alpha...\n");
	    printf("optarg = %s\n", optarg);
	    if (sscanf(optarg, DATATYPE_FMT, &alpha) != 1 || alpha < 0.0 || alpha > 1.0)
		usage();
	    printf("alpha... = %f\n", alpha);
	    break;
	case 'r':
	    if (sscanf(optarg, "%d", &rsize) != 1 || rsize < 0)
		usage();
	    break;
	case 'd':
	    if (sscanf(optarg, "%d", &lpat) != 1 || lpat < 0)
		usage();
	    printf("lpat = %d\n", lpat);
	    break;
	case 'l':
	    if (sscanf(optarg, "%d", &real_lpat) != 1 || real_lpat < 0)
		usage();
	    printf("real_lpat = %d\n", real_lpat);
	    break;
	case 'p':
	    if (sscanf(optarg, "%d", &npat) != 1 || npat < 0)
		usage();
	    printf("npat = %d\n", npat);
	    break;
	case 'm':
	    if (sscanf(optarg, "%d", &size_limit) != 1 || size_limit < 0)
		usage();
	    printf("size_limit = %d\n", size_limit);
	    break;
#if 0
	case 't':
	    if (sscanf(optarg, "%d", &threads) != 1 || threads < 1)
		usage();
	    printf("threads = %d\n", threads);
	    break;
#endif
	case 's':
	    if (sscanf(optarg, "%d", &skip_patterns) != 1 || skip_patterns < 0)
		usage();
	    printf("skip_patterns = %d\n", skip_patterns);
	    break;
	case 'f':
	    if (sscanf(optarg, "%s", suffix) != 1)
		usage();
	    has_suffix = 1;
	    printf("suffix = %s\n", suffix);
	    break;
	case 'u':
	    prune_clusters = 1;
	    printf("prune_clusters = %d\n", prune_clusters);
	    break;
	case 'c':
	    load_centroids = 1;
	    printf("load_centroids = %d\n", load_centroids);
	    break;
	case 'x':
	    print_clusters = 1;
	    printf("print_clusters = %d\n", print_clusters);
	    break;
	case 'g':
	    dflag = 1;
	    printf("dflag = %d\n", dflag);
	    break;
	case 'w':
		strcpy(nnb_out_fname, optarg);
		output_nnbs = 1;
	    break;
	case 'i':
		strcpy(nnb_inp_fname, optarg);
		input_nnbs = 1;
	    break;
	case 'b':
	    read_binary_file = 1;
	    printf("read_binary_file = %d\n", read_binary_file);
	    break;
	case 'y':
	    swap_bytes = 1;
	    printf("swap_bytes = %d\n", swap_bytes);
	    break;
	case 'e':
		strcpy(cl_infname, optarg);
	    break;
	case '?':
	    usage();
	    break;
	}
    }

#if 1
	printf("Running on %d threads\n", 1);
#endif

	if (alpha != 1.0)
		one_minus_alpha_rev = 1.0 / (1.0 - alpha);
	else {
		one_minus_alpha_rev = 0.0;	/* it's a solution. However it makes no sense, that's why..*/
		if (rsize != 1) {
			printf("WARNING: r = %d and a = %f. Setting r = 1\n", rsize, alpha);
			rsize = 1;
		}
	}

	printf("alpha = %f  rsize = %d\n", alpha, rsize);	

	if (real_lpat == 0)	real_lpat = lpat;	

    if (optind + 2 < argc)
	usage();

    if (!(optind < argc) || !strcmp(argv[optind], "-"))
	fp = stdin;
    else
	IfErr(fp = fopen(argv[optind], "r")) {
	    printf( "%s: cannot open file %s\n", argv[0], argv[optind]);
	    exit(1);
	}

	strcpy(infname, argv[optind]);
	strcpy(outfname, infname);
	if (has_suffix)
	{
		strcat(outfname, ".");
		strcat(outfname, suffix);
	}
	else
	{
		char tmpbuffer[80];
		sprintf(tmpbuffer, ".%d", getpid());
		strcat(outfname, tmpbuffer);
	}
	strcat(outfname, ".out");
    
	IfErr(read_pattern(fp, &pattern, lpat, npat)) {
		printf( "%s: cannot read pattern\n", program);
		exit(1);
    	}

	printf("cl_infname = %s\n", cl_infname);
	IfErr(cl_fp = fopen(cl_infname, "r")) {
	    printf( "%s: cannot open file %s\n", argv[0], cl_infname);
	    exit(1);
	}

	    IfErr(read_centroids_pattern(cl_fp, &means, &rep, &pats, lpat, &csize)) {
		printf( "%s: cannot read centroids\n", program);
		exit(1);
	    }
    
	printf("pattern = %p, npat = %d, lpat = %d\n", pattern, npat, lpat);
    
/*    if (vflag)*/
	printf( "read %d patterns:  size = %d\n", npat, lpat);

	cluster(pattern, means, rep, pats, lpat, npat);

	/* assignment, evaluation and querying */
	assign(g_item, pattern, lpat, npat, 0, npat);


	return;
/*    exit(0);*/
}

int main (int argc, char * argv [])
{
	my_main(argc, argv);
	return 0;
}


/*#define memalign(x, y)	malloc(y)*/


void cluster(DATATYPE **pattern, DATATYPE **means, DATATYPE **rep, int **pats, int lpat, int npat)
{
	register int i, j, k, nodes = npat, cno;
	my_time_t t1, t2, t11, t22;
	my_time_t start_cluster_t, stop_cluster_t;
	my_time_t init_leaf_nodes_time = 0.0, init_nnb_time = 0.0, clustering_time = 0.0, find_mdp_time = 0.0, merge_time = 0.0, update_nnb_time = 0.0, pruning_time = 0.0;
	my_time_t curr_t = 0.0;

	struct BTree *item;
	struct nnb_info *nnb;
	
	int chunk;
	int pruned_nodes = 0;
	int times_here = 0;
	int irep;

	if (posix_memalign((void **)&item, 4096, csize*sizeof(struct BTree))) {
		printf( "%s: not enough core\n", program);
		exit(1);
	}

	g_item = item; /* used by assign() */
	/*
	 * initialize leaf nodes
	 */
 
	t1 = my_gettime();
	irep = 0;
	for (i = 0; i < csize; i++) {
#if 0
		item[i].mean = pattern[i];	/* memory already allocated */
#else	/* keep unmodified the patterns (input data) */
		item[i].mean = malloc(lpat*sizeof(DATATYPE));
		memcpy(item[i].mean, means[i], lpat*sizeof(DATATYPE));
#endif
		item[i].root = TRUE;
		item[i].size = centroid_size[i];	/* ... */
		item[i].full = FALSE;
		item[i].pats = pats[i];
//		item[i].pats = calloc(1, 1024*sizeof(int));	/* xxx */
//		item[i].pats[0] = i;	/* must be read from file - otherwise we post-assign points to clusters */

/*		item[i].leaf = i;*/
		item[i].distance = 0.0;
/*		item[i].l_tree = item[i].r_tree = NULL;*/
		
		rsize = centroid_rsize[i];
		
		IfErr (item[i].rep = calloc(rsize, sizeof(DATATYPE *))) {
		    printf( "%s: not enough core\n", program);
		    exit(1);
		}
#if 1		/* Optimization.. */
		if ((rsize == 1)&&(alpha == 1.0)) {
			item[i].rep[0] = item[i].mean;
		}
		else
#endif
		{
			for (k = 0; k < rsize; k++) {
				/*memcpy(item[i].rep[k], rep[irep], lpat*sizeof(DATATYPE));*/
				/*free(rep[irep]);*/
				item[i].rep[k] = rep[irep];	/* already allocated */
				irep++;
			}
		}

	}
	

	t2 = my_gettime();
	init_leaf_nodes_time = t2 - t1;
    

	if (print_clusters) {
		print_results(stdout, item, csize, lpat);
	}


//	assign(item, pattern, lpat, npat, 0, npat);

	return;
}

static double cure_distance(struct BTree *x, struct BTree *y, int lpat)
{
	register int i, j;
	double min_dist = MAXFLOAT, dist;
	int xmax, ymax;

	if ((x->full == TRUE) || (y->full == TRUE)) {
		return 1e99; //DBL_MAX;
		//printf("why (%d %d)?\n", x->size, y->size);
		//exit(1);
	}

	if (x->size > rsize)
		xmax = rsize;
	else
		xmax = x->size;

	if (y->size > rsize)
		ymax = rsize;
	else
		ymax = y->size;

	for (i=0; i<xmax; ++i) 
		for (j=0; j<ymax; ++j)
			if ((dist = distance(x->rep[i], y->rep[j], lpat)) < min_dist)
				min_dist = dist;

    return min_dist;
}

static double cure_pat_cluster_distance(DATATYPE *p, struct BTree *y, int lpat)
{
	register int i, j;
	double min_dist = MAXFLOAT, dist;
	int xmax, ymax;

	if (y->size > rsize)
		ymax = rsize;
	else
		ymax = y->size;

	if ((dist = distance(p, y->mean, lpat)) < min_dist)
			min_dist = dist;

	for (j=0; j<ymax; ++j)
		if ((dist = distance(p, y->rep[j], lpat)) < min_dist)
			min_dist = dist;

	return min_dist;
}

static double distance(DATATYPE *pat1, DATATYPE *pat2, int lpat)
{
	register int i;
	double   dist = 0.0;

	for (i = 0; i < lpat; i++) {
		double   diff = 0.0;

#if 0
#ifndef NO_DONTCARES
		if (!IS_DC(pat1[i]) && !IS_DC(pat2[i]))
#endif
#endif
		diff = pat1[i] - pat2[i];

		switch (norm) {
		double   adiff;

		case 2:
			dist += diff * diff;
			break;
		case 1:
			dist += fabs(diff);
			break;
		case 0:
			if ((adiff = fabs(diff)) > dist)
			dist = adiff;
			break;
		default:
			dist += pow(fabs(diff), (double) norm);
			break;
		}
	}

	return dist;
//	return root(dist);
}

static double root(double dist)
{
	if (dist == 0) return 0;

	switch (norm) {
	case 2:
		return sqrt(dist);
	case 1:
	case 0:
		return dist;
	default:
		return pow(dist, 1 / (double) norm);
	}
}

#undef isnan
#define isnan(x)	(0)

int read_pattern(FILE *Pfile, DATATYPE ***patternP, int lpattern, int npattern)
{
        register int i;       
        int     status;
        int     real_lpattern = real_lpat;

        /***** these local variables are temporary storage and are ****    
         ***** copied to the real variables if there is no error ******/
        int     ipattern;
        DATATYPE **pattern;

    /* allocate space for input/target arrays */
        IfErr(pattern = new_2d_array_of(npattern, lpattern, DATATYPE)) {
                printf("cannot allocate memory for patterns\n");
                exit(1);
        }

#if 1
        ydata = malloc(npattern*sizeof(DATATYPE));
        printf("npattern = %d ydata = %p\n", npattern, ydata);
        FILE *fpin;
        fpin = open_traindata();
        printf("fpin = %p\n", fpin);

        for (ipattern = 0; ipattern < npattern; ipattern++) {
                for (i = 0; i < real_lpattern; i++) {
                        pattern[ipattern][i] = read_nextnum(fpin);
                }
                ydata[ipattern] = read_nextnum(fpin);
#if 0
                printf("pat %d: ", ipattern);
                for (i = 0; i < real_lpattern; i++) {
                        printf("%f ", pattern[ipattern][i]);
                }
                printf(" : %f", ydata[i]);
                printf("\n");
#endif                        
        }              
        fclose(fpin);
        goto label100;
#endif


label100:                  
    /* free any space already allocated for patterns */
    if (*patternP != NULL)
        free_2d_array(*patternP, npattern);

    *patternP = pattern;        /* input array */

    return MY_OK;               /* patterns were read in without error */


}

int read_centroids_pattern(FILE *Pfile, DATATYPE ***meansP, DATATYPE ***repP, int ***patsP, int lpattern, int *pncluster)
{
    register int i;
    int     status;

    /***** these local variables are temporary storage and are ****
     ***** copied to the real variables if there is no error ******/
    int     icluster;
    DATATYPE **rep;
    DATATYPE **means;
    int      **pats;
    int    irep, k;
	int ncluster;

	/* read ncluster */
	IfErr (status = fscanf(Pfile, "%s", buffer)) {
		fprintf(stderr,"cannot read number of clusters");
		exit(1);
	}
	IfErr (status = sscanf(buffer, "%d", &ncluster)) {
		fprintf(stderr,"cannot read number of clusters");
		exit(1);
	}

	printf("Number of clusters = %d\n", ncluster);
	*pncluster = ncluster;	// csize 


    /* allocate space for input/target arrays */
    IfErr(means = new_2d_array_of(ncluster, lpattern, DATATYPE)) {	/* this is for the centroid */
	fprintf(stderr, "cannot allocate memory for patterns\n");
	exit(1);
    }

    if ((rsize == 1)&&(alpha == 1.0)) {
    	/* do nothing: Centroid == Representative point */
    }
    else
        IfErr(rep = new_2d_array_of(ncluster*rsize, lpattern, DATATYPE)) {	/* this is for the centroid */
		fprintf(stderr, "cannot allocate memory for patterns\n");
		exit(1);
	}
    

     IfErr(pats = calloc(1, csize*sizeof(int *))) {
	fprintf(stderr, "cannot allocate memory for points\n");
	exit(1);
     }

    /**** this loop reads in one line from pattern file,**
     **** stores each pattern into pattern buffer    *****/

    centroid_size = malloc(ncluster*sizeof(int));
    if (centroid_size == NULL) {
	printf("cannot allocate memory for centroid_size\n");
	exit(1);
    }

    centroid_rsize = malloc(ncluster*sizeof(int));
    if (centroid_rsize == NULL) {
	printf("cannot allocate memory for centroid_rsize\n");
	exit(1);
    }

    irep = 0;
    for (icluster = 0; icluster < ncluster; icluster++) {
#if 1 /*ndef READ_BINARY_FILE */
	float f;
	int integer;

	/* read centroid no */
	IfErr (status = fscanf(Pfile, "%s", buffer)) {
		fprintf(stderr,"cannot read centroid # %d\n", icluster);
		exit(1);
	}
	IfErr (status = sscanf(buffer, "%d", &integer)) {
		fprintf(stderr,"cannot read centroid # %d", icluster);
		exit(1);
	}

	/* read size */
	IfErr (status = fscanf(Pfile, "%s", buffer)) {
		fprintf(stderr,"cannot read size for centroid # %d", icluster);
		exit(1);
	}
	IfErr (status = sscanf(buffer, "%d", &integer)) {
		fprintf(stderr,"cannot read size for centroid # %d", icluster);
		exit(1);
	}

	centroid_size[icluster] = integer;

	/* read rsize */
	IfErr (status = fscanf(Pfile, "%s", buffer)) {
		fprintf(stderr,"cannot read size for centroid # %d", icluster);
		exit(1);
	}
	IfErr (status = sscanf(buffer, "%d", &integer)) {
		fprintf(stderr,"cannot read size for centroid # %d", icluster);
		exit(1);
	}

	centroid_rsize[icluster] = integer;

	int rsize = centroid_rsize[icluster];
	int isize = centroid_size[icluster];

	/* read mean */
	/* C: */
	IfErr (status = fscanf(Pfile, "%s", buffer)) {
		fprintf(stderr,"cannot read pattern # %d", icluster);
		exit(1);
	}
		
	for (i = 0; i < lpattern; i++) {
		IfErr (status = fscanf(Pfile, "%s", buffer)) {
			fprintf(stderr,"cannot read pattern # %d", icluster);
			exit(1);
		}
		IfErr (status = sscanf(buffer, "%f", &f)) {
			fprintf(stderr,"cannot read pattern # %d", icluster);
			exit(1);
		}
		means[icluster][i] = f + SHIFT_FACTOR;
	}

	/* read representative points */
	if ((rsize == 1)&&(alpha == 1.0)) {
    		/* Centroid == Representative point : Just read the rep point and ignore it */
		IfErr (status = fscanf(Pfile, "%s", buffer)) {
			fprintf(stderr,"cannot read pattern # %d", icluster);
			exit(1);
		}
		
		for (i = 0; i < lpattern; i++) {
			IfErr (status = fscanf(Pfile, "%s", buffer)) {
				fprintf(stderr,"cannot read pattern # %d", icluster);
				exit(1);
			}
			IfErr (status = sscanf(buffer, "%f", &f)) {
				fprintf(stderr,"cannot read pattern # %d", icluster);
				exit(1);
			}
			/*rep[irep][i] = f + SHIFT_FACTOR;*/
		}
    	}
	else {
		for (k = 0; k < rsize; k++) {
			if (k < centroid_size[icluster]) {
				IfErr (status = fscanf(Pfile, "%s", buffer)) {
					fprintf(stderr,"cannot read pattern # %d", icluster);
					exit(1);
				}
		
				for (i = 0; i < lpattern; i++) {
					IfErr (status = fscanf(Pfile, "%s", buffer))  {
						fprintf(stderr,"cannot read pattern # %d", icluster);
						exit(1);
					}
					IfErr (status = sscanf(buffer, "%f", &f)) {
						fprintf(stderr,"cannot read pattern # %d", icluster);
						exit(1);
					}
					rep[irep][i] = f + SHIFT_FACTOR;
				}
			}
			else {
				/* not used */
			}
			irep++;		
		}
	}


	/* read points (pats) for this cluster */
	IfErr(pats[icluster] = calloc(1, isize*sizeof(int))) {
		fprintf(stderr, "cannot allocate memory for points of cluster %d\n", icluster);
		exit(1);
	}

	for (k = 0; k < isize; k++) {
		IfErr (status = fscanf(Pfile, "%s", buffer))  {
			fprintf(stderr,"cannot read pattern # %d", icluster);
			exit(1);
		}
		IfErr (status = sscanf(buffer, "%d", &integer)) {
			fprintf(stderr,"cannot read pattern # %d", icluster);
			exit(1);
		}
		pats[icluster][k] = integer;
	}

#else
	float f;
	IfErr (status =  fread(&f, 4, 1, Pfile)) {
		fprintf(stderr,"cannot read pattern # %d", icluster);
		exit(1);
	}
	for (i = 0; i < lpattern; i++) {
		IfErr (status = fread(&f, 4, 1, Pfile)) {
			fprintf(stderr,"cannot read pattern # %d", icluster);
			exit(1);
		}
		pattern[ipattern][i] = f + SHIFT_FACTOR;
	}
#endif
#if 0
	printf("pat %d", ipattern);
	for (i = 0; i < lpattern; i++) {
		printf("%f ", pattern[ipattern][i]);
	}
	printf("\n");
#endif
    }
    /* if there is any error, these pointers below aren't changed */

    /* free any space already allocated for patterns */
    if (*meansP != NULL)
	free_2d_array(*meansP, ncluster);

    *meansP = means;	/* input array */
    
    
    if (*repP != NULL)
	free_2d_array(*repP, ncluster);
    
    *repP = rep;	/* input array */

    if (*patsP != NULL)
	printf("why?\n");
	//free_2d_array(*repP, ncluster);

	*patsP = pats;
    	
    return MY_OK;		/* patterns were read in without error */
}



void print_rep_points(FILE *f, struct BTree *item, int cno, int lpat)
{
	register int i, j;

	if (f == stdout)
		printf("**** Cluster %d from CURE Rep Points ****\n", cno);
	fprintf(f, "%d\t%d\t%d\n", cno, item->size, (item->size < rsize)? item->size: rsize);

/**/	
	fprintf(f, "C:\t");    
	for (j=0; j<lpat; ++j)
		fprintf(f, "%f ", item->mean[j] - SHIFT_FACTOR);
	fprintf(f, "\n");
	
	for (i=0; i<item->size && i<rsize; ++i) {
		fprintf(f, "R:\t");
		for (j=0; j<lpat; ++j)
			fprintf(f, "%f ", item->rep[i][j] - SHIFT_FACTOR);
		fprintf(f, "\n");
	}
/**/
}

void print_results(FILE *f, struct BTree *item, int npat, int lpat)
{
	int i, cno;
	
//	printf("csize = %d\n", csize);
	if ((csize > 0)&&(print_clusters)) {  /* explicit size is given */
		cno = 0;
		for (i = 0; i < npat; i++) {
			if (item[i].root == TRUE && item[i].pruned == FALSE) {
				//printf("CLUSTER %d AT ENTRY %d\n", cno, i);
				print_rep_points(f, &item[i], cno, lpat);
				++cno;
			}
			else {
			}
		}
/*
		printf("-1 ****\n");
*/
	}
}

/*** ***/

typedef struct _clinfo
{
	struct BTree *pitem;
	int *elems;
	int nelems;
	int maxelems;
} clinfo;


void assign(struct BTree *item, DATATYPE **pattern, int lpat, int npat, int startpat, int endpat)
{
	int i, j,p, k;
	int nclusters;
	clinfo *cluster;
	double min_dist;
	int clust_id;
	double dist;
	int nl;

#if 0	// AS IT IS IN CLUSTER_OMP
	nclusters = 0;
	for (i=0; i < npat; ++i) {
		if (item[i].root == TRUE && item[i].pruned == FALSE) nclusters++;
	}
#else
	nclusters = csize;
#endif
	printf("nclusters = %d\n", nclusters);

	cluster = malloc(nclusters*sizeof(clinfo));
#if 0	// AS IT IS IN CLUSTER_OMP
	for (i=0,k=0; i < npat; ++i) {
		if (item[i].root == TRUE && item[i].pruned == FALSE)  {
			cluster[k].pitem = &item[i];
			cluster[k].nelems = 0;
			int maxelems = (size_limit > 2*item[i].size) ? size_limit : 2*item[i].size;
			cluster[k].maxelems = maxelems;
			cluster[k].elems = calloc(1, maxelems*sizeof(int));
			//printf("cluster %d item %d size %d\n", k, i, item[i].size);
			k++;
		}
	}
#else
        for (i=0; i < nclusters; ++i) {
                cluster[i].pitem = &item[i];
                cluster[i].nelems = 0;
                int maxelems = 2*size_limit; //(size_limit > 2*item[i].size) ? size_limit : 2*item[i].size;
                cluster[i].maxelems = maxelems;
                cluster[i].elems = calloc(1, maxelems*sizeof(int));
                //printf("cluster %d item %d size %d\n", k, i, item[i].size);
        }
#endif

#if 1
	double cssize[nclusters];
	for (i = 0; i < nclusters; i++) {
		cssize[i] = (double)cluster[i].pitem->size;
	}
	double mins, maxs, avgs, stds;
	mins = compute_min(cssize, nclusters);
	maxs = compute_max(cssize, nclusters);
	avgs = compute_mean(cssize, nclusters);
	stds = compute_std(cssize, nclusters, avgs);
	printf("mins = %.1f\n", mins);
	printf("maxs = %.1f\n", maxs); 
	printf("avgs = %.1f\n", avgs); 
	printf("stds = %.1f\n", stds);  
#endif

	double t0, t1;

	t0 = my_gettime();
	struct BTree *pitem;
	for (p = 0; p < npat; p++) {
#if 0	// AS IT IS IN CLUSTER_OMP
		if (item[p].pruned == TRUE) continue;	// assign it as outlier?
#endif
		min_dist = MAXFLOAT;
		clust_id = -1;
		for (i=0; i < nclusters; ++i) {
			pitem = cluster[i].pitem;
			dist = cure_pat_cluster_distance(pattern[p], pitem, lpat);
			if (dist < min_dist) {
				min_dist = dist;
				clust_id = i;
			}
		}

		nl = cluster[clust_id].nelems;
		if (nl == cluster[clust_id].maxelems) {
			printf("too many points assigned to cluster %d\n", clust_id);
			exit(1);
		}
		cluster[clust_id].elems[nl] = p;
		cluster[clust_id].nelems++;
	}
	t1 = my_gettime();
	printf("ASSIGNMENT TIME = %f seconds\n", t1-t0);

	for (i=0; i < nclusters; ++i) {
		struct BTree *pitem = cluster[i].pitem;
//		printf("cluster %d itemsize %d nelems %d\n", i, pitem->size, cluster[i].nelems);
/*
		printf("assigned points (%d):", cluster[i].nelems);
		for (nl = 0; nl < cluster[i].nelems; nl++)
			printf("%d ", cluster[i].elems[nl]);
		printf("\n");
		printf("init points(%d):", pitem->size);
		for (nl = 0; nl < pitem->size; nl++)
			printf("%d ", pitem->pats[nl]);
		printf("\n");
*/

	}


	/* evaluate both sets of clusters */

//	norm = 2;

	#define Xnclusters	1024
	double var1[nclusters];	// average distance of all points in cluster i to centroid Ci  (var = square of distances?)
	static double D[Xnclusters][Xnclusters];
	static double R1[Xnclusters][Xnclusters];	// built upon var1 :  [var(i)+var(j)]/dij, where dij = dist(Ci, Cj)
	static double R2[Xnclusters][Xnclusters];	// built upon var1 :  [var(i)+var(j)]/dij, where dij = dist(Ci, Cj)
	double Ri1[nclusters];	// max R[i][j=0..nclusters-1]
	double Ri2[nclusters];	// max R[i][j=0..nclusters-1]
	double DB1, DB2;
	//	double DB = 1/nclusters*sum(Ri);

	double s_dist;
	for (i= 0; i < nclusters; i++) {
		struct BTree *pitem = cluster[i].pitem;
		s_dist = 0.0;
		for (nl = 0; nl < pitem->size; nl++) {
			int p = pitem->pats[nl];
			dist = root(distance(pattern[p], pitem->mean, lpat));
			s_dist += dist;
		}
		var1[i] = s_dist/nl;
//		printf("var1[%d] = %f\n", i, var1[i]);
	}

	double var2[nclusters];	// average distance of all points in cluster i to centroid Ci  (var = square of distances?)
	for (i= 0; i < nclusters; i++) {
		struct BTree *pitem = cluster[i].pitem;
		s_dist = 0.0;
		for (nl = 0; nl < cluster[i].nelems; nl++) {
			int p = cluster[i].elems[nl];
			dist = root(distance(pattern[p], pitem->mean, lpat));
			s_dist += dist;
		}
		var2[i] = s_dist/nl;
//		printf("var2[%d] = %f\n", i, var2[i]);
	}

	for (i= 0; i < nclusters; i++) {
		struct BTree *pitem1 = cluster[i].pitem;
		for (j= 0; j < nclusters; j++) {
			struct BTree *pitem2 = cluster[j].pitem;
			dist = root(distance(pitem1->mean, pitem2->mean, lpat));
			D[i][j] = dist;
		}
	}

	for (i= 0; i < nclusters; i++) {
		for (j= 0; j < nclusters; j++) {
			if (i == j)
				R1[i][j] = 0.0;
			else
				R1[i][j] = (var1[i] + var1[j]) / D[i][j];
		}
	}


	for (i= 0; i < nclusters; i++) {
		for (j= 0; j < nclusters; j++) {
			if (i == j)
				R2[i][j] = 0.0;
			else
				R2[i][j] = (var2[i] + var2[j]) / D[i][j];
		}
	}

	for (i= 0; i < nclusters; i++) {
		double maxR = -1;
		for (j= 0; j < nclusters; j++) {
			if (i == j) continue;
			if (R1[i][j] > maxR) maxR = R1[i][j];
		}
		Ri1[i] = maxR;
	}

	for (i= 0; i < nclusters; i++) {
		double maxR = -1;
		for (j= 0; j < nclusters; j++) {
			if (i == j) continue;
			if (R2[i][j] > maxR) maxR = R2[i][j];
		}
		Ri2[i] = maxR;
	}

	
	DB1 = 0.0;
	for (i = 0; i < nclusters; i++) DB1 += Ri1[i];
	DB1 /= nclusters;

	DB2 = 0.0;
	for (i = 0; i < nclusters; i++) DB2 += Ri2[i];
	DB2 /= nclusters;
	

	printf("DB1 = %lf DB2 = %lf\n", DB1, DB2);


//	double *ydata;

//	ydata = malloc(npat*sizeof(DATATYPE));
//	for (i = 0; i < npat; i++)
//		ydata[i] = cross(pattern[i], lpat);


	/* Query some points now */
	double x[lpat], *yreal, yp;
	FILE *fp1;
	FILE *fp2;
	double sse1 = 0.0, mse1;
	double sse2 = 0.0, mse2;
	double fcc_t = 0.0;
	double st1 = 0.0, stone1;
	double st2 = 0.0, stone2;
	double err1, sum_err1 = 0.0;
	double err2, sum_err2 = 0.0;
	int t;
	int tot_hits1 = 0, tot_hits2 = 0;
	int tot_visits1 = 0, tot_visits2 = 0;
	double nndist_ratio1 = 0.0, nndist_ratio2 = 0.0;
	//srand(time(0));

	fp1 = fopen("output.pcure1.txt","w");
	fp2 = fopen("output.pcure2.txt","w");

//#define QUERYELEMS	1000

	void myknn(double **xdata, double *q, int npat, int lpat, int knn, int *nn_x, double *nn_d);
	FILE *fpin;
	fpin = open_querydata();
	yreal = malloc(QUERYELEMS*sizeof(double));
	for (t = 0; t < QUERYELEMS; t++) {
                for (k = 0; k < lpat; k++)
                        x[k] = read_nextnum(fpin);

		yreal[t] = read_nextnum(fpin);
/*		for (k = 0; k < lpat; k++)
			fprintf(stdout,"%.5f ", x[k]);
		fprintf(stdout,"\n");*/

		#define KNB	(NNBS)
		int ex_nn_x[256];	// MAX_NNB
		double ex_nn_d[256];
		myknn(pattern, x, npat, lpat, KNB, ex_nn_x, ex_nn_d);

#if 0
		printf("(0) nnbs: ");
		for (i = 0; i < KNB; i++) {
			printf("%d(%d %.2f) ", ex_nn_x[i], 0, ex_nn_d[i]); 
		}
		printf("\n");
#endif
 
//		yreal[t] = cross(x, lpat);

		t0 = my_gettime();
		/* find KNC nearest clusters */
		#define KNC	(NNCS)
		int nc_x[KNC];
		double nc_d[KNC];
		int knc = KNC;

		int i, max_i;
		double max_d, new_d;

		for (i = 0; i < knc; i++) {
			nc_x[i] = -1;
			nc_d[i] = MAXFLOAT;
		}

		max_d = compute_max_pos(nc_d, knc, &max_i);
		for (i = 0; i < nclusters; i++) {
			pitem = cluster[i].pitem;
			new_d = cure_pat_cluster_distance(x, pitem, lpat);
			if (new_d < max_d) {
				nc_x[max_i] = i;
				nc_d[max_i] = new_d;
			}
			max_d = compute_max_pos(nc_d, knc, &max_i);
			//printf("max_d = %lf\n", max_d);
		}
	
//		for (i = 0; i < knn; i++) {
//			printf("i=%d nn_d=%f nn_x=%d\n", i, nn_d[i], nn_x[i]);		
//		}


		int temp_x, j;
		double temp_d;
		for (i = (knc - 1); i > 0; i--) {
			for (j = 1; j <= i; j++) {
				if (nc_d[j-1] > nc_d[j]) {
					temp_d = nc_d[j-1]; nc_d[j-1] = nc_d[j]; nc_d[j] = temp_d;
					temp_x = nc_x[j-1]; nc_x[j-1] = nc_x[j]; nc_x[j] = temp_x;
				}
			}
		}
		t1 = my_gettime();
		fcc_t = t1-t0;


		/* nc_x: sorted (wrt distance) indeces of nearest clusters */
/*		printf("nc_x: ");
		for (i = 0; i < knc; i++) printf("%d ", nc_x[i]);
		printf("\n");*/

		/* (1) now find KNB closest neighbors from that cluster */
		t0 = my_gettime();

		int nn_x[KNB], nn_cl[KNB];
		double nn_d[KNB];
		int knn = KNB;

		for (nl = 0; nl < knn; nl++) {
			nn_x[nl] = -1;
			nn_d[nl] = MAXFLOAT-nl;
			nn_cl[nl] = -1;
			//printf("nn_d[%d]=%f\n", i, nn_d[i]);		
		}

		int cl, visited;
		visited = 0;
		for (cl = 0; cl < KNC; cl++) {
			clust_id = nc_x[cl];
			struct BTree *pitem = cluster[clust_id].pitem;
			max_d = compute_max_pos(nn_d, knn, &max_i);	// MAXFLOAT, 0
			for (nl = 0; nl < pitem->size; nl++) {
				visited++;
				int p = pitem->pats[nl];
				new_d = root(distance(x, pattern[p], lpat));
				//new_d = compute_dist(x, pattern[p], lpat);
				if (new_d < max_d) {
					nn_x[max_i] = p;
					nn_d[max_i] = new_d;
					nn_cl[max_i] = cl;
				}
				max_d = compute_max_pos(nn_d, knn, &max_i);
				//printf("max_d = %lf\n", max_d);
			}
		}
		tot_visits1 += visited;
	
//		for (i = 0; i < knn; i++) {
//			printf("i=%d nn_d=%f nn_x=%d\n", i, nn_d[i], nn_x[i]);		
//		}


		int temp_cl;
		for (i = (knn - 1); i > 0; i--) {
			for (j = 1; j <= i; j++) {
				if (nn_d[j-1] > nn_d[j]) {
					temp_d = nn_d[j-1]; nn_d[j-1] = nn_d[j]; nn_d[j] = temp_d;
					temp_x = nn_x[j-1]; nn_x[j-1] = nn_x[j]; nn_x[j] = temp_x;
					temp_cl = nn_cl[j-1]; nn_cl[j-1] = nn_cl[j]; nn_cl[j] = temp_cl;
				}
			}
		}


		double sum_v1 = 0.0;
		for (i = 0; i < knn; i++) {
			sum_v1 += ydata[nn_x[i]];
		}	
		yp = sum_v1 / knn;
		t1 = my_gettime();
		st1 += (t1-t0) + fcc_t;
		if (t == 0) stone1 = (t1-t0) + fcc_t;
		err1 = 100.0*fabs((yp-yreal[t])/yreal[t]);

		sse1 += (yreal[t]-yp)*(yreal[t]-yp);

		for (k = 0; k < lpat; k++) 
			fprintf(fp1,"%.5f ", x[k]);
		fprintf(fp1,"%.5f %.5f %.2f\n", yreal[t], yp, err1);
		sum_err1 += err1;


		/**/
		int hits = 0;
		for (i = 0; i < KNB; i++) {
			for (j = 0; j < KNB; j++) {
				if (nn_x[i] == ex_nn_x[j]) {
					hits++;
					break;
				}
			}
		}
		tot_hits1 += hits;
		nndist_ratio1 += (1- (compute_sum(ex_nn_d, KNB)/compute_sum(nn_d, KNB)));
#if 0
		printf("(1) nnbs: ");
		//for (i = 0; i < knn; i++) printf("%d(%d,%.5lf,%.5lf) ", nn_x[i], nn_cl[i], nn_d[i], compute_dist_v(x, pattern[nn_x[i]], lpat));
		for (i = 0; i < knn; i++) printf("%d(%d %.2f) ", nn_x[i], nn_cl[i], nn_d[i]);
		printf("\n");
		printf("Hits1: %d / %d\n", hits, KNB);
#endif

		/**/


		/* (2) now find KNB closest neighbor from that cluster */
		t0 = my_gettime();

		//#define KNB	(8)
		//int nn_x[KNB];
		//double nn_d[KNB];
		//int knn = KNB;

		for (nl = 0; nl < knn; nl++) {
			nn_x[nl] = -1;
			nn_d[nl] = MAXFLOAT-nl;
			nn_cl[nl] = -1;
			//printf("nn_d[%d]=%f\n", i, nn_d[i]);		
		}

		visited = 0;
		for (cl = 0; cl < KNC; cl++) {
			clust_id = nc_x[cl];
			max_d = compute_max_pos(nn_d, knn, &max_i);	// MAXFLOAT, 0
			for (nl = 0; nl < cluster[clust_id].nelems; nl++) {
				visited++;
				int p = cluster[clust_id].elems[nl];
				new_d = root(distance(x, pattern[p], lpat));
				//new_d = compute_dist(x, pattern[p], lpat);
				if (new_d < max_d) {
					nn_x[max_i] = p;
					nn_d[max_i] = new_d;
					nn_cl[max_i] = cl;
				}
				max_d = compute_max_pos(nn_d, knn, &max_i);
				//printf("max_d = %lf\n", max_d);
			}
		}
		tot_visits2 += visited;
	
//		for (i = 0; i < knn; i++) {
//			printf("i=%d nn_d=%f nn_x=%d\n", i, nn_d[i], nn_x[i]);		
//		}

		for (i = (knn - 1); i > 0; i--) {
			for (j = 1; j <= i; j++) {
				if (nn_d[j-1] > nn_d[j]) {
					temp_d = nn_d[j-1]; nn_d[j-1] = nn_d[j]; nn_d[j] = temp_d;
					temp_x = nn_x[j-1]; nn_x[j-1] = nn_x[j]; nn_x[j] = temp_x;
					temp_cl = nn_cl[j-1]; nn_cl[j-1] = nn_cl[j]; nn_cl[j] = temp_cl;
				}
			}
		}

		double sum_v2 = 0.0;
		for (i = 0; i < knn; i++) {
			sum_v2 += ydata[nn_x[i]];
		}	
		yp = sum_v2 / knn;
		t1 = my_gettime();
		st2 += (t1-t0) + fcc_t;
		if (t == 0) stone2 = (t1-t0) + fcc_t;
		err2 = 100.0*fabs((yp-yreal[t])/yreal[t]);

		sse2 += (yreal[t]-yp)*(yreal[t]-yp);

		for (k = 0; k < lpat; k++) 
			fprintf(fp2,"%.5f ", x[k]);
		fprintf(fp2,"%.5f %.5f %.2f\n", yreal[t], yp, err2);
		sum_err2 += err2;

		/**/
		//int 
		hits = 0;
		for (i = 0; i < KNB; i++) {
			for (j = 0; j < KNB; j++) {
				if (nn_x[i] == ex_nn_x[j]) {
					hits++;
					break;
				}
			}
		}
		tot_hits2 += hits;
		nndist_ratio2 += (1- (compute_sum(ex_nn_d, KNB)/compute_sum(nn_d, KNB)));
#if 0
		printf("(2) nnbs: ");
		//for (i = 0; i < knn; i++) printf("%d(%d,%.5lf,%.5lf) ", nn_x[i], nn_cl[i], nn_d[i], compute_dist_v(x, pattern[nn_x[i]], lpat));
		for (i = 0; i < knn; i++) printf("%d(%d %.2f) ", nn_x[i], nn_cl[i], nn_d[i]);
		printf("\n");
		printf("Hits2: %d / %d\n", hits, KNB);
#endif
		/**/

		///////
	}	
	
	double ymean = compute_mean(yreal, QUERYELEMS);
	double var = compute_var(yreal, QUERYELEMS, ymean);
	mse1 = sse1/QUERYELEMS;
	mse2 = sse2/QUERYELEMS;

	fclose(fpin);
	printf("avg(err1) = %.2f\n", sum_err1/t);
	fclose(fp1);
	st1 = st1*1000.0;
	stone1 = stone1*1000.0;
	printf("MSE1 on test data (%d) = %f (in %lf ms, init: %lf ms, rest: %lf ms (%lf ms/req))\n", t, mse1, st1, stone1, st1-stone1, (st1-stone1)/(t-1));
	printf("G1 = 1 - (MSE1/Var) = %.6lf\n", 1-(mse1/var));
	printf("AVG Hits1 = (%d/%d) = %.2f%%\n", tot_hits1, QUERYELEMS*KNB, 100.0*tot_hits1/(QUERYELEMS*KNB));
	printf("AVG Visits1 = (%d/%d) = %.2f%%\n", tot_visits1, QUERYELEMS*npat, 100.0*tot_visits1/(QUERYELEMS*npat));
	printf("AVG (1-Dx/D) = %.6lf\n", nndist_ratio1/QUERYELEMS);
	
	printf("avg(err2) = %.2f\n", sum_err2/t);
	fclose(fp2);
	st2 = st2*1000.0;
	stone2 = stone2*1000.0;
	printf("MSE2 on test data (%d) = %f (in %lf ms, init: %lf ms, rest: %lf ms (%lf ms/req))\n", t, mse2, st2, stone2, st2-stone2, (st2-stone2)/(t-1));
	printf("G2 = 1 - (MSE2/Var) = %.6lf\n", 1-(mse2/var));
	printf("AVG Hits2 = (%d/%d) = %.2f%%\n", tot_hits2, QUERYELEMS*KNB, 100.0*tot_hits2/(QUERYELEMS*KNB));
	printf("AVG Visits2 = (%d/%d) = %.2f%%\n", tot_visits2, QUERYELEMS*npat, 100.0*tot_visits2/(QUERYELEMS*npat));
	printf("AVG (1-Dx/D) = %.6lf\n", nndist_ratio2/QUERYELEMS);
}




void myknn(double **xdata, double *q, int npat, int lpat, int knn, int *nn_x, double *nn_d)
{
	int i, max_i;
	double max_d, new_d;
	
	for (i = 0; i < knn; i++) {
		nn_x[i] = -1;
		nn_d[i] = 1e99-i;
//		printf("nn_d[%d]=%f\n", i, nn_d[i]);		
	}
	
	max_d = compute_max_pos(nn_d, knn, &max_i);
	for (i = 0; i < npat; i++) {
		new_d = root(distance(q, xdata[i], lpat));	// + norm 
		if (new_d < max_d) {
			nn_x[max_i] = i;
			nn_d[max_i] = new_d;
		}
		max_d = compute_max_pos(nn_d, knn, &max_i);
//		printf("max_d = %lf\n", max_d);
	}
	
//	for (i = 0; i < knn; i++) {
//		printf("i=%d nn_d=%f nn_x=%d\n", i, nn_d[i], nn_x[i]);		
//	}


	int temp_x, j;
	double temp_d;
	for (i = (knn - 1); i > 0; i--) {
		for (j = 1; j <= i; j++) {
			if (nn_d[j-1] > nn_d[j]) {
				temp_d = nn_d[j-1]; nn_d[j-1] = nn_d[j]; nn_d[j] = temp_d;
				temp_x = nn_x[j-1]; nn_x[j-1] = nn_x[j]; nn_x[j] = temp_x;
			}
		}
	}

/*	for (i = 0; i < n; i++) printf("%.5f ", p[i]);
	printf("\n");
	printf("nnbs: ");
	for (i = 0; i < knn; i++) printf("%d ", nn_x[i]);
//	for (i = 0; i < knn; i++) printf("%d(%.5lf,%.5lf) ", nn_x[i], nn_d[i], compute_dist_v(p, xdata[nn_x[i]], n));
	printf("\n");
*/

	return;
}

