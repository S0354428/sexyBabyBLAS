/**********************************************************************
 *
 * DIRECT LINEAR SOLVER
 *
 * Andrew J. Pounds, Ph.D.
 * Spring 2018
 *
 * Unless otherwise noted, all code and methods belong to the author.
 * Equations for Gaussian Elimnation with Partial Pivoting and the the
 * LU Decomposition we adapted from Golub and van Loan,
 * "Matrix Computations", Johns Hopkins University press, 1996.
 *
 **********************************************************************/

#ifdef __cplusplus
extern "C" {
#endif
	void dls_( int *threads, int *len,  double *a, double *b, double*c );
#ifdef __cplusplus
}
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/*  S E R I A L   C O D E  */

/* Function prototype for code used in dls */
int strictlyDiagonallyDominant( int N, double *a );


void dls_( int *threads, int *len,  double *a, double *b, double *x ){

	int i, j, k, N, u;
	int singular, iPivot;
	double pivotMax, tmp, *y;
	double sum;
	double ZERO = 0.0;
	int *p;

	N = *len;

	if ( !strictlyDiagonallyDominant( N, a ) ) {

		p = (int*)malloc( (N-1) * sizeof(int) );
		for (k=0; k<N-1; k++) *(p+k) = k;

		// Gaussian elimination with partial pivoting
		for (k=0; k<N-1; k++) {
			double *col_k = a + k;          // pointer to top of column k

			// find pivot
			pivotMax = *(a + k*N + k);
			iPivot = k;
			for (u=k; u<N; u++) {
				double val = fabs(*(a + u*N + k));
				if ( val > fabs(pivotMax) ) {
					pivotMax = *(a + u*N + k);
					iPivot = u;
				}
			}

			// swap rows k and iPivot
			if ( iPivot != k ) {
				double *row_k = a + k*N;
				double *row_p = a + iPivot*N;
				for (j=k; j<N; j++) {
					tmp      = *(row_k + j);
					*(row_k + j) = *(row_p + j);
					*(row_p + j) = tmp;
				}
			}

			*(p+k) = iPivot;

			if ( *(a + k*N + k) != ZERO ) {
				double *row_k  = a + k*N;
				double pivot_inv = 1.0 / *(a + k*N + k);   // strength reduction: multiply instead of divide

				for (int rows=k+1; rows<N; rows++) {
					double *row_r = a + rows*N;
					double factor = *(row_r + k) * pivot_inv;
					*(row_r + k) = factor;

					// inner loop — pointer walk, local factor kept in register
					double *rr = row_r + k + 1;
					double *rk = row_k + k + 1;
					const int inner_len = N - (k+1);
					const int ulim = inner_len - (inner_len % 4);

					int jj;
					for (jj=0; jj<ulim; jj+=4) {
						*(rr+jj)   -= factor * *(rk+jj);
						*(rr+jj+1) -= factor * *(rk+jj+1);
						*(rr+jj+2) -= factor * *(rk+jj+2);
						*(rr+jj+3) -= factor * *(rk+jj+3);
					}
					for (; jj<inner_len; jj++)
						*(rr+jj) -= factor * *(rk+jj);
				}
			} else {
				printf( "Element a[%d][%d] = %f\n", k, k, *(a+k*N+k));
				printf( " *** MATRIX A IS SINGULAR *** \n");
				printf( "    -- EXECUTION HALTED --\n");
				free(p);
				exit(1);
			}
		}

		// Apply same row operations to b
		for (k=0; k<N-1; k++) {
			tmp      = *(b+k);
			*(b+k)   = *(b + *(p+k));
			*(b + *(p+k)) = tmp;

			double bk  = *(b+k);
			double *bj = b + k + 1;
			double *ak = a + k;          // column k of A, starting at row k+1
			for (j=k+1; j<N; j++)
				*(b+j) -= bk * *(a + N*j + k);
		}

		// Backward substitution (Ux=y)
		*(b+N-1) = *(b+N-1) / *(a + N*(N-1) + (N-1));
		for (i=N-2; i>=0; i--) {
			double *row_i = a + i*N;
			double *bp    = b + i + 1;
			double t0 = 0.0, t1 = 0.0, t2 = 0.0, t3 = 0.0;
			const int blen = N - (i+1);
			const int ulim = blen - (blen % 4);

			int jj;
			for (jj=0; jj<ulim; jj+=4) {
				t0 += *(row_i + i+1+jj)   * *(bp+jj);
				t1 += *(row_i + i+1+jj+1) * *(bp+jj+1);
				t2 += *(row_i + i+1+jj+2) * *(bp+jj+2);
				t3 += *(row_i + i+1+jj+3) * *(bp+jj+3);
			}
			double acc = t0 + t1 + t2 + t3;
			for (; jj<blen; jj++)
				acc += *(row_i + i+1+jj) * *(bp+jj);

			*(b+i) = ( *(b+i) - acc ) / *(row_i + i);
		}

		for (i=0; i<N; i++) *(x+i) = *(b+i);

		free(p);

	} else {

		// strictly diagonally dominant path — LU without pivoting
		singular = 1;
		i = 0;
		while ( i<N && singular ) {
			singular = *(a + i*N + i) == ZERO;
			i++;
		}
		if ( singular ) {
			printf( " *** MATRIX A IS SINGULAR *** \n");
			printf( "    -- EXECUTION HALTED -- \n");
			exit(1);
		}

		// LU factorization (no pivoting needed)
		for (k=0; k<N-1; k++) {
			double *row_k    = a + k*N;
			double pivot_inv = 1.0 / *(a + k*N + k);

			for (int rows=k+1; rows<N; rows++) {
				double *row_r = a + rows*N;
				double factor = *(row_r + k) * pivot_inv;
				*(row_r + k)  = factor;

				double *rr = row_r + k + 1;
				double *rk = row_k + k + 1;
				const int inner_len = N - (k+1);
				const int ulim = inner_len - (inner_len % 4);

				int jj;
				for (jj=0; jj<ulim; jj+=4) {
					*(rr+jj)   -= factor * *(rk+jj);
					*(rr+jj+1) -= factor * *(rk+jj+1);
					*(rr+jj+2) -= factor * *(rk+jj+2);
					*(rr+jj+3) -= factor * *(rk+jj+3);
				}
				for (; jj<inner_len; jj++)
					*(rr+jj) -= factor * *(rk+jj);
			}
		}

		// Forward substitution (Ly=b)
		for (k=0; k<N-1; k++) {
			double bk = *(b+k);
			for (j=k+1; j<N; j++)
				*(b+j) -= bk * *(a + N*j + k);
		}

		// Backward substitution (Ux=y)
		*(b+N-1) = *(b+N-1) / *(a + N*(N-1) + (N-1));
		for (i=N-2; i>=0; i--) {
			double *row_i = a + i*N;
			double *bp    = b + i + 1;
			double t0 = 0.0, t1 = 0.0, t2 = 0.0, t3 = 0.0;
			const int blen = N - (i+1);
			const int ulim = blen - (blen % 4);

			int jj;
			for (jj=0; jj<ulim; jj+=4) {
				t0 += *(row_i + i+1+jj)   * *(bp+jj);
				t1 += *(row_i + i+1+jj+1) * *(bp+jj+1);
				t2 += *(row_i + i+1+jj+2) * *(bp+jj+2);
				t3 += *(row_i + i+1+jj+3) * *(bp+jj+3);
			}
			double acc = t0 + t1 + t2 + t3;
			for (; jj<blen; jj++)
				acc += *(row_i + i+1+jj) * *(bp+jj);

			*(b+i) = ( *(b+i) - acc ) / *(row_i + i);
		}

		for (i=0; i<N; i++) *(x+i) = *(b+i);
	}
}


int strictlyDiagonallyDominant( int N, double *a ) {

	int testPassed, row, i;
	double sum;

	testPassed = 1;
	for (row=0; row<N; row++) {
		if (testPassed) {
			double *row_ptr = a + row*N;
			double diag    = fabs(*(row_ptr + row));
			sum = 0.0;
			for (i=0; i<N; i++) sum += fabs(*(row_ptr + i));
			sum -= diag;
			testPassed = diag > sum;
		}
	}
	return testPassed;
}
