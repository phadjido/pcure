#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <limits.h>
#include <float.h>
#include "cluster.h"
#include "func.c"

extern double *ydata;
extern int size_limit;

typedef struct _clinfo
{
	struct BTree *pitem;
	int *elems;
	int nelems;
	int maxelems;
} clinfo;

void evaluate(struct BTree *item, DATATYPE **pattern, int lpat, int npat, int startpat, int endpat)
{
	int i, j,p, k;
	int nclusters;
	clinfo *cluster;
	double min_dist;
	int clust_id;
	double dist;
	int nl;

	nclusters = 0;
	for (i=0; i < npat; ++i) {
		if (item[i].root == TRUE && item[i].pruned == FALSE) nclusters++;
	}
	printf("nclusters = %d\n", nclusters);

	cluster = malloc(nclusters*sizeof(clinfo));
	for (i=0, k=0; i < npat; ++i) {
		if (item[i].root == TRUE && item[i].pruned == FALSE)  {
			cluster[k].pitem = &item[i];
			cluster[k].nelems = 0;
			printf("size_limit=%d\n", size_limit);
			if (size_limit == INT_MAX) size_limit = npat/2 + npat%2;
			int maxelems = size_limit*2;	//(size_limit > 2*item[i].size) ? size_limit : 2*item[i].size;
			cluster[k].maxelems = maxelems;
			cluster[k].elems = calloc(1, maxelems*sizeof(int));
			printf("cluster %d item %d size %d\n", k, i, item[i].size);
			k++;
		}
	}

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
		if (item[p].pruned == TRUE) continue;	// assign it as outlier?
		min_dist = DBL_MAX;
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
			printf("too many points assigned to cluster %d (%d)\n", clust_id, nl);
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

#if 1
//	double cssize[nclusters];
	for (i = 0; i < nclusters; i++) {
		cssize[i] = (double)cluster[i].nelems;
	}
//	double mins, maxs, avgs, stds;
	mins = compute_min(cssize, nclusters);
	maxs = compute_max(cssize, nclusters);
	avgs = compute_mean(cssize, nclusters);
	stds = compute_std(cssize, nclusters, avgs);
	printf("mins = %.1f\n", mins);
	printf("maxs = %.1f\n", maxs);
	printf("avgs = %.1f\n", avgs);
	printf("stds = %.1f\n", stds);
#endif

	/* evaluate both sets of clusters */

	#define Xnclusters	1024
	double var1[nclusters];	// average distance of all points in cluster i to centroid Ci  (var = square of distances?)
	static double D[Xnclusters][Xnclusters];
	static double R1[Xnclusters][Xnclusters];	// built upon var1 :  [var(i)+var(j)]/dij, where dij = dist(Ci, Cj)
	static double R2[Xnclusters][Xnclusters];	// built upon var2 :  [var(i)+var(j)]/dij, where dij = dist(Ci, Cj)
	double Ri1[nclusters];	// max R[i][j=0..nclusters-1]
	double Ri2[nclusters];	// max R[i][j=0..nclusters-1]
	double DB1, DB2;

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

	fp1 = fopen("output.pcure1.txt","w");
	fp2 = fopen("output.pcure2.txt","w");

	FILE *fpin;
	fpin = open_querydata();
	yreal = malloc(QUERYELEMS*sizeof(double));
	for (t = 0; t < QUERYELEMS; t++) {
		for (k = 0; k < lpat; k++)
			x[k] = read_nextnum(fpin);
#if defined(SURROGATES)
		yreal[t] = read_nextnum(fpin);
#else
		yreal[t] = 0.0;
#endif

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
			nc_d[i] = DBL_MAX;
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
		}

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

		/* nc_x: sorted (wrt distance) indices of nearest clusters */
		/* printf("nc_x: ");
		for (i = 0; i < knc; i++) printf("%d ", nc_x[i]);
		printf("\n");*/

		/* (1) now find KNB closest neighbors from that cluster */
		t0 = my_gettime();

		int nn_x[KNB], nn_cl[KNB];
		double nn_d[KNB];
		int knn = KNB;

		for (nl = 0; nl < knn; nl++) {
			nn_x[nl] = -1;
			nn_d[nl] = DBL_MAX-nl;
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
			}
		}
		tot_visits1 += visited;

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

		int dim = PROBDIM;
		int x_knn;
		int nd = knn;	// number of points
		double xd[MAX_NNB*PROBDIM];	// points
		double fd[MAX_NNB];		// function values

		for (i = 0; i < knn; i++) {
			if (nn_x[i] == -1) break;

			fd[i] = ydata[nn_x[i]];
			for (j = 0; j < PROBDIM; j++) {
				xd[i*dim+j] = pattern[nn_x[i]][j]; // xdata
			}
		}

		nd = i; // x_knn;
		yp = predict_value(dim, nd, xd, fd, x, nn_d);	// x = query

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

		for (nl = 0; nl < knn; nl++) {
			nn_x[nl] = -1;
			nn_d[nl] = DBL_MAX-nl;
			nn_cl[nl] = -1;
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
			}
		}
		tot_visits2 += visited;

		for (i = (knn - 1); i > 0; i--) {
			for (j = 1; j <= i; j++) {
				if (nn_d[j-1] > nn_d[j]) {
					temp_d = nn_d[j-1]; nn_d[j-1] = nn_d[j]; nn_d[j] = temp_d;
					temp_x = nn_x[j-1]; nn_x[j-1] = nn_x[j]; nn_x[j] = temp_x;
					temp_cl = nn_cl[j-1]; nn_cl[j-1] = nn_cl[j]; nn_cl[j] = temp_cl;
				}
			}
		}

		for (i = 0; i < knn; i++) {
			if (nn_x[i] == -1) break;

			fd[i] = ydata[nn_x[i]];
			for (j = 0; j < PROBDIM; j++) {
				xd[i*dim+j] = pattern[nn_x[i]][j]; // xdata
			}
		}

		nd = i; // x_knn;
		yp = predict_value(dim, nd, xd, fd, x, nn_d);	// x = query

		t1 = my_gettime();
		st2 += (t1-t0) + fcc_t;
		if (t == 0) stone2 = (t1-t0) + fcc_t;
		err2 = 100.0*fabs((yp-yreal[t])/yreal[t]);

		sse2 += (yreal[t]-yp)*(yreal[t]-yp);

		for (k = 0; k < lpat; k++)
			fprintf(fp2,"%.5f ", x[k]);
		fprintf(fp2,"%.5f %.5f %.2f\n", yreal[t], yp, err2);
		sum_err2 += err2;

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
		for (i = 0; i < knn; i++) printf("%d(%d %.2f) ", nn_x[i], nn_cl[i], nn_d[i]);
		printf("\n");
		printf("Hits2: %d / %d\n", hits, KNB);
#endif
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
	}

	max_d = compute_max_pos(nn_d, knn, &max_i);
	for (i = 0; i < npat; i++) {
		new_d = root(distance(q, xdata[i], lpat));	// + norm
		if (new_d < max_d) {
			nn_x[max_i] = i;
			nn_d[max_i] = new_d;
		}
		max_d = compute_max_pos(nn_d, knn, &max_i);
	}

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

	return;
}
