/**********************************************************************
 *
 * ITERATIVE LINEAR SOLVER
 *
 * Andrew J. Pounds, Ph.D.
 * Spring 2018
 *
 * Unless otherwise noted, all code and methods belong to the author.
 * Equations for the Jacoby iterative solver we adapted from Golub
 * and van Loan, "Matrix Computations", Johns Hopkins University press,
 * 1996.
 *
 **********************************************************************/

#ifdef __cplusplus
extern "C" {
#endif
	void ils_( int *threads, int *len,  double *a, double *b, double *x );
#ifdef __cplusplus
}
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*  S E R I A L   C O D E  */

void  dls_( int *threads, int *len, double *a, double *b, double *x );
int zerosAlongDiagonal( int N, double *a );
int converged( int N, double *a, double *b );

void ils_( int *threads, int *len,  double *a, double *b, double *x ){

	int i, j, N, iteration;
	double s0, s1, s2, s3;
	int ITERATION_MAX = 2000;
	double *x0;

	N = *len;

	if ( !zerosAlongDiagonal( N, a ) ) {

		x0 = (double*)malloc( N * sizeof(double) );

		// initialize x to zero, x0 to b so first convergence check fails
		for (i=0; i<N; i++) *(x+i)  = 0.0;
		for (i=0; i<N; i++) *(x0+i) = *(b+i);

		ITERATION_MAX = fmax(ITERATION_MAX, N/3);

		iteration = 0;
		while ( !converged(N, x, x0) && iteration < ITERATION_MAX ) {

			// copy x -> x0
			for (i=0; i<N; i++) *(x0+i) = *(x+i);

			// Jacobi update: x[i] = (b[i] - sum_{j!=i} A[i][j]*x0[j]) / A[i][i]
			for (i=0; i<N; i++) {
				double *row_i   = a + i*N;     // pointer to row i of A
				double diag_inv = 1.0 / *(row_i + i);   // strength reduction: one divide per row
				double bi       = *(b+i);

				// sum over j < i  (lower part)
				s0 = 0.0; s1 = 0.0; s2 = 0.0; s3 = 0.0;
				const int lo_lim = i - (i % 4);
				int j;
				for (j=0; j<lo_lim; j+=4) {
					s0 += *(row_i+j)   * *(x0+j);
					s1 += *(row_i+j+1) * *(x0+j+1);
					s2 += *(row_i+j+2) * *(x0+j+2);
					s3 += *(row_i+j+3) * *(x0+j+3);
				}
				double sum1 = s0 + s1 + s2 + s3;
				for (; j<i; j++)
					sum1 += *(row_i+j) * *(x0+j);

				// sum over j > i  (upper part)
				s0 = 0.0; s1 = 0.0; s2 = 0.0; s3 = 0.0;
				const int up_start = i+1;
				const int up_len   = N - up_start;
				const int up_lim   = up_start + (up_len - (up_len % 4));
				for (j=up_start; j<up_lim; j+=4) {
					s0 += *(row_i+j)   * *(x0+j);
					s1 += *(row_i+j+1) * *(x0+j+1);
					s2 += *(row_i+j+2) * *(x0+j+2);
					s3 += *(row_i+j+3) * *(x0+j+3);
				}
				double sum2 = s0 + s1 + s2 + s3;
				for (; j<N; j++)
					sum2 += *(row_i+j) * *(x0+j);

				*(x+i) = ( bi - sum1 - sum2 ) * diag_inv;
			}

			iteration++;
		}

		free(x0);

		if ( iteration == ITERATION_MAX ) {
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


int zerosAlongDiagonal( int N, double *a ) {
	int i, foundZero;
	foundZero = 0;
	for (i=0; i<N; i++) {
		if (!foundZero)
			foundZero = fabs(*(a + i*N + i)) == 0.0;
	}
	return foundZero;
}


int converged( int N, double *a, double *b ) {

	double const TOL = 5.0e-15;
	double sum, maxb;
	double d0, d1, d2, d3;
	double s0, s1, s2, s3;
	int i;
	const int ulim = N - (N % 4);

	// find max of b and compute 2-norm of (a-b) in one fused pass, unrolled 4x
	maxb = fabs(*(b+0));
	s0 = 0.0; s1 = 0.0; s2 = 0.0; s3 = 0.0;

	for (i=0; i<ulim; i+=4) {
		double mb0 = fabs(*(b+i));
		double mb1 = fabs(*(b+i+1));
		double mb2 = fabs(*(b+i+2));
		double mb3 = fabs(*(b+i+3));
		if (mb0 > maxb) maxb = mb0;
		if (mb1 > maxb) maxb = mb1;
		if (mb2 > maxb) maxb = mb2;
		if (mb3 > maxb) maxb = mb3;

		d0 = *(a+i)   - *(b+i);
		d1 = *(a+i+1) - *(b+i+1);
		d2 = *(a+i+2) - *(b+i+2);
		d3 = *(a+i+3) - *(b+i+3);
		s0 += d0*d0;
		s1 += d1*d1;
		s2 += d2*d2;
		s3 += d3*d3;
	}
	sum = s0 + s1 + s2 + s3;
	for (; i<N; i++) {
		double mb = fabs(*(b+i));
		if (mb > maxb) maxb = mb;
		double d = *(a+i) - *(b+i);
		sum += d*d;
	}

	sum = sqrt(sum);
	return (sum/maxb < TOL);
}
