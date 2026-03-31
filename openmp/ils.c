#ifdef __cplusplus
extern "C" {
#endif
	void ils_( int *threads, int *len, double *a, double *b, double *x );
#ifdef __cplusplus
}
#endif

/*  O p e n M P     C O D E  */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

/* Forward declarations of helper functions */
void  dls_( int *threads, int *len, double *a, double *b, double *x );
int   zerosAlongDiagonal( int N, double *a );
int   converged( int N, double *a, double *b );

void ils_( int *threads, int *len, double *a, double *b, double *x ) {

	int i, j, N, iteration;
	int ITERATION_MAX = 2000;
	double *x0;

	N = *len;

	omp_set_num_threads(*threads);

	/* Fall back to direct solver if zeros on diagonal */
	if ( !zerosAlongDiagonal( N, a ) ) {

		x0 = (double *) malloc( N * sizeof(double) );

		/* Initialize x to zero */
		for (i = 0; i < N; i++) *(x + i)  = 0.0;

		/* Fill x0 with b so initial convergence test fails */
		for (i = 0; i < N; i++) *(x0 + i) = *(b + i);

		ITERATION_MAX = fmax( ITERATION_MAX, N/3 );
		iteration = 0;

		/* Jacobi iteration loop */
		while ( !converged(N, x, x0) && iteration < ITERATION_MAX ) {

			/* Copy current x into x0 before computing new x */
			for (i = 0; i < N; i++) *(x0 + i) = *(x + i);

			iteration++;

			/* Parallel Jacobi sweep -- each thread owns a slice of rows.
			 * Reads only from x0 (previous iteration), writes only to x.
			 * No race condition: each row of x is written by exactly one thread. */
#pragma omp parallel shared(a, b, x, x0, N) private(i, j)
			{
#pragma omp for
				for (i = 0; i < N; i++) {

					double *row_i   = a + i*N;
					double diag_inv = 1.0 / *(row_i + i);
					double bi       = *(b + i);
					double sum      = 0.0;

					/* Sum over all j != i using pointer arithmetic */
					for (j = 0; j < i; j++) {
						sum += *(row_i + j) * *(x0 + j);
					}
					for (j = i + 1; j < N; j++) {
						sum += *(row_i + j) * *(x0 + j);
					}

					*(x + i) = (bi - sum) * diag_inv;
				}
			}
		}

		free(x0);

		if ( iteration >= ITERATION_MAX ) {
			printf(" *** ITERATIVE SOLVER FAILED TO REACH CONVERGENCE AFTER  ***\n");
			printf(" *** %d ITERATIONS, SWITCHING TO DIRECT SOLVER ***\n", iteration);
			dls_( threads, len, a, b, x );
		}

	} else {

		printf(" *** FOUND A ZERO ELEMENT ALONG MATRIX DIAGONAL ***\n");
		printf(" ***  SWITCHING TO DIRECT SOLVER FOR PIVOTING   ***\n");
		dls_( threads, len, a, b, x );
	}
}


/* ---------------------------------------------------------------
 * Helper functions -- identical to serial/pthread versions
 * --------------------------------------------------------------- */

int zerosAlongDiagonal( int N, double *a ) {
	double ZERO = 0.0;
	int i, foundZero;
	foundZero = 0;
	for (i = 0; i < N; i++) {
		if (!foundZero)
			foundZero = fabs(*(a + i*N + i)) == ZERO;
	}
	return foundZero;
}

int converged( int N, double *a, double *b ) {

	double const TOL = 5.0e-15;
	double sum, maxb;
	double d;
	int i;

	maxb = fabs(*(b + 0));
	sum  = 0.0;

	for (i = 0; i < N; i++) {
		double mb = fabs(*(b + i));
		if (mb > maxb) maxb = mb;
		d = *(a + i) - *(b + i);
		sum += d * d;
	}

	sum = sqrt(sum);
	return (sum / maxb < TOL);
}

