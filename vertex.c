#define qh_QHimport
#include "qhull_a.h"

#include <stdlib.h>

int *convexhulln(		// returns an integer matrix of size *pn_v with the index of every input point that is a vertex
	int *pn_v,		// number of vertices (output)
	int *pn_f,		// number of vertices (output)
	coordT points[],	// inputs points
	int numpoints,		// number of points
	int dim			// dimension of points
	)
{
	facetT *facet;
	vertexT *vertex, **vertexp;
	int *K, *Kunique;	// keys
	int k, l;
	int n_v, n_f;		// number of vertices, facets
	int i, j;
	coordT *rows[numpoints];

	for (i=numpoints; i--; ) rows[i]= points+dim*i;

	boolT ismalloc= False;	/* True if qhull should free points in qh_freeqhull() or reallocation */
	char flags[256];	/* option flags for qhull, see qh-quick.htm */
	FILE *outfile= stdout;	/* use NULL to skip qh_produce_output() */
	FILE *errfile= stderr;	/* error messages from qhull code */
	int exitcode;		/* 0 if no error from qhull */

	//	sprintf(flags, "qhull Qt Qx");
	sprintf(flags, "qhull Qx s");

	//	qh_printmatrix (outfile, "input", rows, numpoints, dim);

	//	exitcode= qh_new_qhull (dim, numpoints, points, ismalloc, flags, outfile, errfile;);
	exitcode= qh_new_qhull (dim, numpoints, points, ismalloc, flags, NULL, NULL);

	n_f = qh num_facets;	/* not necessary (?) */
	n_v = qh num_vertices;
	*pn_v = n_v;
	*pn_f = n_f;

	//	printf ("\n%d vertices and %d facets\n", n_v, n_f);
	Kunique = malloc(numpoints * sizeof(int));

	l = 0;
	coordT *coord;
	FORALLvertices{
		coord = vertex->point;
		//printf("%d\n", qh_pointid(vertex->point));
		Kunique[l] = qh_pointid(vertex->point);
		l++;
	}

	//	for (j = 0; j < l; j++) {
	//		printf("%d ", Kunique[j]);
	//		printf("\n");
	//	}

	return Kunique;
}

int is_vertex(double *points, double *query, int numpoints, int dim)
{
	int totnumpoints = numpoints+1;
	int is_vertex_res = 0;

	double *totpoints = malloc(dim*totnumpoints*sizeof(double));

	int i, j;

	int qpos = 0; // numpoints-1;
	for (j = 0; j < dim; j++) totpoints[qpos*dim+j] = query[j];

	for (i = 1; i < totnumpoints; i++)
		for (j = 0; j < dim; j++)
			totpoints[i*dim+j] = points[(i-1)*dim+j];


	int *K, n_v, n_f;

	K = convexhulln(&n_v, &n_f, totpoints, totnumpoints, dim);
	if (K == NULL) {
		printf("convexhulln failed\n");
		is_vertex_res = -1;
		goto out;

	}

	//	printf("n_v = %d\n", n_v);
	//	printf("n_f = %d\n", n_f);

	for (i = 0; i < n_v; i++) {
		if (K[i] == qpos) is_vertex_res = 1;
//		printf("%d ", K[i]);
//		printf("\n");
	}

	free(K);
out:	free(totpoints);
	return is_vertex_res;
}

#define DIM 3		/* dimension of points */
#define TOTpoints 16


#if 0
double my_rand()
{
	return 2.0*drand48()-1.0;
}

int main (int argc, char *argv[]) {
	int dim= DIM;             /* dimension of points */
	int numpoints;            /* number of points */
	int i, j;
	int k;

	if (argc == 2)
		srand48(atoi(argv[1]));
	else
		srand48(1);

	numpoints = 15;

	double *points = malloc(dim*numpoints*sizeof(double));
	for (i = 0; i < numpoints; i++)
		for (j = 0; j < dim; j++)
			points[i*dim+j] = my_rand();

	double *query = (double *) malloc((dim)*sizeof(double));
	for (j = 0; j < dim; j++) query[j] = my_rand();


	int is_v = is_vertex(points, query, numpoints, dim);
	printf("is_vertex(query point) = %d\n", is_v);

	free(query);
	free(points);

	return 0;
} /* main */
#endif
