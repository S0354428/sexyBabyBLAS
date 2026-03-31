#ifdef __cplusplus
extern "C" {
#endif
	void dls_( int *threads, int *len, double *a, double *b, double *x );
#ifdef __cplusplus
}
#endif

/*  O p e n M P     C O D E  */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

/* Forward declaration */
int strictlyDiagonallyDominant( int N, double *a );

void dls_( int *threads, int *len, double *a, double *b, double *x ) {

	int i, j, k, N, u;
	int iPivot;
	double pivotMax, tmp;
	double sum;
	double ZERO = 0.0;
	int *p;

	N = *len;

	omp_set_num_threads(*threads);

	if ( !strictlyDiagonallyDominant( N, a ) ) {

		/* ----------------------------------------------------------
		 * Branch 1: Gaussian Elimination with Partial Pivoting
		 *
		 * The outer wavefront loop (k) is sequential by nature --
		 * each step depends on the previous. We parallelize only
		 * the inner row reduction loop.
		 * ---------------------------------------------------------- */

		p = (int *) malloc( (N-1) * sizeof(int) );
		for (k = 0; k < N-1; k++) *(p+k) = k;

		for (k = 0; k < N-1; k++) {

			/* --- Pivot search: serial (sequential dependency) --- */
			pivotMax = *(a + k*N + k);
			iPivot = k;
			for (u = k; u < N; u++) {
				if ( fabs(*(a + u*N + k)) > fabs(pivotMax) ) {
					pivotMax = *(a + u*N + k);
					iPivot = u;
				}
			}

			/* --- Row swap: serial --- */
			if ( iPivot != k ) {
				for (j = k; j < N; j++) {
					tmp = *(a + k*N + j);
					*(a + k*N + j) = *(a + iPivot*N + j);
					*(a + iPivot*N + j) = tmp;
				}
			}
			*(p+k) = iPivot;

			if ( *(a + k*N + k) != ZERO ) {

				double *row_k    = a + k*N;
				double pivot_inv = 1.0 / *(a + k*N + k);

				/* --- Row reduction: parallelize over rows below k --- */
#pragma omp parallel shared(a, row_k, pivot_inv, k, N) private(i, j)
				{
#pragma omp for
					for (i = k+1; i < N; i++) {
						double *row_i  = a + i*N;
						double factor  = *(row_i + k) * pivot_inv;
						*(row_i + k)   = factor;

						for (j = k+1; j < N; j++) {
							*(row_i + j) -= factor * *(row_k + j);
						}
					}
				}

			} else {
				printf( "Element a[%d][%d] = %f\n", k, k, *(a + k*N + k));
				printf( " *** MATRIX A IS SINGULAR *** \n");
				printf( "    -- EXECUTION HALTED --\n");
				free(p);
				exit(1);
			}
		}

		/* --- Forward elimination on b: serial --- */
		for (k = 0; k < N-1; k++) {
			tmp = *(b + k);
			*(b + k) = *(b + *(p+k));
			*(b + *(p+k)) = tmp;

			for (j = k+1; j < N; j++)
				*(b + j) = *(b + j) - *(b + k) * *(a + N*j + k);
		}

		/* --- Backward substitution: serial --- */
		*(b + N-1) = *(b + N-1) / *(a + N*(N-1) + (N-1));
		for (i = N-2; i >= 0; i--) {
			tmp = 0.0;
			for (j = i+1; j < N; j++) {
				tmp = tmp + *(a + i*N + j) * *(b + j);
			}
			*(b + i) = ( *(b + i) - tmp ) / *(a + i*N + i);
		}

		for (i = 0; i < N; i++) *(x + i) = *(b + i);

		free(p);

	} else {

		/* ----------------------------------------------------------
		 * Branch 2: LU Factorization (strictly diagonally dominant)
		 * ---------------------------------------------------------- */

		int singular = 0;
		for (i = 0; i < N; i++) {
			if ( *(a + i*N + i) == ZERO ) { singular = 1; break; }
		}

		if ( singular ) {
			printf( " *** MATRIX A IS SINGULAR *** \n");
			printf( "    -- EXECUTION HALTED -- \n");
			exit(1);
		}

		for (k = 0; k < N-1; k++) {

			double *row_k    = a + k*N;
			double pivot_inv = 1.0 / *(a + k*N + k);

			/* --- LU inner loop: parallelize over rows below k --- */
#pragma omp parallel shared(a, row_k, pivot_inv, k, N) private(i, j)
			{
#pragma omp for
				for (i = k+1; i < N; i++) {
					double *row_i  = a + i*N;
					double factor  = *(row_i + k) * pivot_inv;
					*(row_i + k)   = factor;

					for (j = k+1; j < N; j++) {
						*(row_i + j) -= factor * *(row_k + j);
					}
				}
			}
		}

		/* --- Forward substitution Ly=b: serial --- */
		for (k = 0; k < N-1; k++) {
			for (j = k+1; j < N; j++)
				*(b + j) = *(b + j) - *(b + k) * *(a + N*j + k);
		}

		/* --- Backward substitution Ux=y: serial --- */
		*(b + N-1) = *(b + N-1) / *(a + N*(N-1) + (N-1));
		for (i = N-2; i >= 0; i--) {
			tmp = 0.0;
			for (j = i+1; j < N; j++) {
				tmp = tmp + *(a + i*N + j) * *(b + j);
			}
			*(b + i) = ( *(b + i) - tmp ) / *(a + i*N + i);
		}

		for (i = 0; i < N; i++) *(x + i) = *(b + i);
	}
}


int strictlyDiagonallyDominant( int N, double *a ) {

	double sum;
	int i, testPassed, row;

	testPassed = 1;
	for (row = 0; row < N; row++) {
		if (testPassed) {
			sum = 0.0;
			for (i = 0; i < N; i++) sum += *(a + row*N + i);
			sum -= fabs(*(a + row*N + row));
			testPassed = fabs(*(a + row*N + row)) > sum;
		}
	}

	return testPassed;
}

