#include <stdio.h>
#include <math.h>
#include <gsl/gsl_linalg.h>
#include <string.h>


typedef struct rbf_s {
	double (*rbfphi)(double r, double e);
	char rbfphi_s[64];
	double rbfconst;

	double *rbfcoeff;
	double rbfsmooth;

	int nsamples;
	int ndim;
	double *xdata;
} rbf_t;


static double rbfphi_linear(double r, double e) { return r; }	//u=r;
static double rbfphi_cubic(double r, double e) { return r*r*r; }	// u=r.*r.*r;
static double rbfphi_gaussian(double r, double e) { return exp(-0.5*r*r/(e*e)); }	// u=exp(-0.5*r.*r/(const*const));
static double rbfphi_multiquadrics(double r, double e) { return sqrt(1+r*r/(e*e)); }	// u=sqrt(1+r.*r/(const*const));
static double rbfphi_thinplate(double r, double e) { return r*r*log(r+1); } // u=r.*r.*log(r+1);

rbf_t *rbf_create(int numSamples, int dim, double *s, const double * v, char *function)
{
	int size = numSamples + (dim+1);

	double m[size*size];
	double values[size];
	double norm;

	int i, j, k;

	rbf_t *rbf = calloc(1, sizeof(struct rbf_s));

	rbf->rbfphi = rbfphi_linear;
	strcpy(rbf->rbfphi_s, "rbfphi_linear");

	if (!strcmp(function, "linear")) {
			rbf->rbfphi = rbfphi_linear;
			strcpy(rbf->rbfphi_s, "rbfphi_linear");
	}
	if (!strcmp(function, "cubic")) {
			rbf->rbfphi = rbfphi_cubic;
			strcpy(rbf->rbfphi_s, "rbfphi_cubic");
	}
	if (!strcmp(function, "gaussian")) {
			rbf->rbfphi = rbfphi_gaussian;
			strcpy(rbf->rbfphi_s, "rbfphi_gaussian");
	}
	if (!strcmp(function, "multiquadrics")) {
			rbf->rbfphi = rbfphi_multiquadrics;
			strcpy(rbf->rbfphi_s, "rbfphi_multiquadrics");
	}
	if (!strcmp(function, "thinplate")) {
			rbf->rbfphi = rbfphi_thinplate;
			strcpy(rbf->rbfphi_s, "rbfphi_thinplate");
	}

	rbf->nsamples = numSamples;
	rbf->ndim = dim;
	rbf->xdata = s;

//	options.('RBFConstant') = (prod(max(x')-min(x'))/nXCount)^(1/nXDim); %approx. average distance between the nodes 

	double maxd[dim], mind[dim];
	double prod = 1;

	for (j = 0; j < dim; ++j) {
		maxd[j] = s[0*dim+j];
		mind[j] = s[0*dim+j];
		for (i = 1; i < numSamples; i++) {
			if (maxd[j] < s[i*dim+j]) maxd[j] = s[i*dim+j];
			if (mind[j] > s[i*dim+j]) mind[j] = s[i*dim+j];
		}
		prod = prod*( (maxd[j]-mind[j])/numSamples);
	}
	rbf->rbfconst = pow(prod, 1.0/dim);

	//	prepare system
	for (i = 0; i < numSamples; ++i) {
		values[i] = v[i];
		for (j = 0; j < numSamples; ++j)
		{
			norm = 0.0;
			for (k = 0; k < dim; k++) norm += pow(s[i*dim+k]-s[j*dim+k], 2.0);
			norm = sqrt(norm);
			m[i*size+j] = rbf->rbfphi(norm, rbf->rbfconst);
		}
	}

	for (i = numSamples+1; i < size; i++) {
		values[i] = 0.0;
		for (j = numSamples+1; j < size; ++j)
		{
			m[i*size+j] = 0.0;
		}
	}

	i = numSamples;
	for (j = 0; j < i; j++) m[i*size+j]=1;

	j = numSamples;
	for (i = 0; i < j; i++) m[i*size+j]=1;

	for (i = 0; i < numSamples; ++i) {
		for (j = 0; j < dim; ++j) {
			m[i*size+(numSamples+1+j)] = s[i*dim+j];
			m[(numSamples+1+j)*size+i] = s[i*dim+j];	// symmetric
		}
	}

#if 0
	for (i = 0; i < size; ++i) {
		for (j = 0; j < size; ++j) {
			printf("%lf ", m[i*size+j]);
		}
		printf("\n");
	}


	for (i = 0; i < numSamples; ++i) {
		for (j = 0; j < dim; ++j)
		{
			printf("%lf ", s[i*dim+j]);
		}
		printf("\n");
	}
#endif

	// solve the system to compute weights
	// SVD svd(m);
	// bool status = svd.solve(values, &weights);

	gsl_matrix_view mv = gsl_matrix_view_array (m, size, size);
	gsl_vector_view bv = gsl_vector_view_array (values, size);
	gsl_vector *xv = gsl_vector_alloc (size);

#if 0
	int status;

	gsl_permutation * p = gsl_permutation_alloc (size);
	gsl_linalg_LU_decomp (&mv.matrix, p, &status);
	//	if (status)	error_checking_here
	gsl_linalg_LU_solve (&mv.matrix, p, &bv.vector, xv);

	printf ("x = \n");
	gsl_vector_fprintf (stdout, xv, "%g");
#else
	gsl_matrix* A;
	gsl_matrix* V;
	gsl_matrix* U;
	gsl_vector* S;
	gsl_matrix_view vcov;

	A = gsl_matrix_alloc(size,size);
	S = gsl_vector_alloc(size);
	V = gsl_matrix_alloc(size,size);

	vcov = gsl_matrix_view_array(m, size, size);
	gsl_matrix_memcpy(A, &(vcov.matrix));

	gsl_linalg_SV_decomp_jacobi(A, V, S);
	// the U result is written to A.
	U = A;

	gsl_linalg_SV_solve (A, V, S, &bv.vector, xv);

	gsl_matrix_free(A);
	gsl_matrix_free(V);
	gsl_vector_free(S);
#endif


	//	store the weights
	rbf->rbfcoeff = malloc(size*sizeof(double));
	for (i = 0; i < size; i++) {
		rbf->rbfcoeff[i] = gsl_vector_get (xv, i);
	}

	//	gsl_permutation_free (p);
	gsl_vector_free (xv);

	return rbf;
}

void rbf_clear(rbf_t *rbf)
{
	free(rbf->rbfcoeff);
	memset(rbf, 0, sizeof(rbf));	// rbf->rbfcoeff = NULL;
}

void rbf_destroy(rbf_t *rbf)
{
	rbf_clear(rbf);
	free(rbf);
}

//double rbf_interp(int numSamples, int dim, double *p, double *s, rbf_t *rbf)
double rbf_interp(double *p, rbf_t *rbf)
{
	int numSamples, dim;
	double *s;
	numSamples = rbf->nsamples;
	dim = rbf->ndim;
	s = rbf->xdata;

//	printf("rbf->nsamples = %d\n", rbf->nsamples);
//	printf("rbf->ndim = %d\n", rbf->ndim);

	int i, k;
	int size = numSamples + (dim+1);

	double res = 0.0;


	double norm, norms[numSamples];
#if 0
	for  (i = 0; i < size; ++i) {
		printf("w[%d]=%lf\n", i, rbf->rbfcoeff[i]);
	}
#endif
	for  (i = 0; i < numSamples; ++i) {
		norm = 0.0;
		for (k = 0; k < dim; k++) norm += pow(p[k]-s[i*dim+k], 2.0);
		norms[i] = sqrt(norm);
	}

	res = 0;
	res = rbf->rbfcoeff[numSamples];

	for  (i = 0; i < numSamples; ++i) {
		res += rbf->rbfcoeff[i] * rbf->rbfphi(norm, rbf->rbfconst);
	}

	for  (i = 0; i < dim; ++i) {
		res += rbf->rbfcoeff[i+numSamples+1] * p[i];
	}

	return res;
}


#if 0
int main (void)
{
	int nsamples = 4;
	int ndim = 2;
	rbf_t *rbf;

	double xdata[4*2] =	{0.00, 0.00,
									 0.00, 1.00,
									 1.00, 0.00,
									 1.00, 1.00};
	double ydata[4] = { 1, 2, 3, 4};

	double point[2] = {0.50, 0.50};	// point of interest

	double fi;

	//	rbf.rbfphi = rbfphi_linear;
	//	rbf.rbfphi = rbfphi_cubic;
	//	rbf.rbfphi = rbfphi_gaussian;
	//	rbf.rbfphi = rbfphi_multiquadrics;
	//	rbf.rbfphi = rbfphi_thinplate;

	rbf = rbf_create(nsamples, ndim, xdata, ydata, "linear");
	//	printf("rbfcon = %lf\n", rbf->rbfconst);
	//	printf("nsamples = %d\n", rbf->nsamples);

	//	fi = rbf_interp(nsamples, ndim, point, xdata, rbf);
	fi = rbf_interp(point, rbf);
	printf("fi = %lf\n", fi);

	rbf_clear(rbf);

	return 0;
}
#endif
