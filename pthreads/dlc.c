/**********************************************************************
 *
 * DIRECT LINEAR SOLVER -- PTHREADS VERSION
 *
 * Andrew J. Pounds, Ph.D.
 * Spring 2018
 *
 * Luis Santana - With Claude.ai
 * Spring 2026
 *
 * This pthreads implementation of dls.c was generated with assistance from
 * Claude 3.5 Sonnet (Anthropic) using a structured multi‑turn prompt sequence.
 * Prompts and interaction transcript are included in the assignment submission.
 * All algorithmic behavior, output format, and interfaces were preserved exactly.
 *
 *
 * Pthreads parallelization of the inner (rows) loop of both the
 * Gaussian Elimination with Partial Pivoting and LU Factorization
 * branches. The outer wavefront loop (k) remains sequential.
 * Forward and backward substitution phases remain serial.
 *
 **********************************************************************/

#ifdef __cplusplus
extern "C" {
#endif
    void dls_( int *threads, int *len,  double *a, double *b, double *x );
#ifdef __cplusplus
}
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>

/* Function prototypes */

int strictlyDiagonallyDominant( int N, double *a );
void *dls_thread_worker(void *arg);

/* Struct for passing data to thread functions */

struct args {
    int N;
    int k;
    int startRow;
    int stopRow;
    double *Aptr;
};


void dls_( int *threads, int *len, double *a, double *b, double *x ) {

    int i, j, k, N, u;
    int singular, iPivot;
    double pivotMax, tmp;
    double sum;
    double ZERO = 0.0;
    int *p;

    int numThreads = *threads;
    N = *len;

    int numRows, startRow, stopRow;
    int *numberOfRows;
    pthread_t *thread_id;
    struct args *thread_args;

    if ( ! strictlyDiagonallyDominant( N, a ) ) {

        /* ----------------------------------------------------------
         * Branch 1: Gaussian Elimination with Partial Pivoting
         * ---------------------------------------------------------- */

        p = malloc( (N-1) * sizeof(int) );
        for (k=0; k<N-1; k++) *(p+k) = k;

        for (k=0; k<N-1; k++) {

            /* --- Pivot search and row swap: serial (sequential dependency) --- */

            pivotMax = *(a+k*N+k);
            iPivot = k;
            for (u=k; u<N; u++) {
                if ( fabs(*(a+u*N+k)) > fabs(pivotMax) ) {
                    pivotMax = *(a+u*N+k);
                    iPivot = u;
                }
            }
            if ( iPivot != k ) {
                u = iPivot;
                for (j=k; j<N; j++) {
                    tmp = *(a+k*N+j);
                    *(a+k*N+j) = *(a+u*N+j);
                    *(a+u*N+j) = tmp;
                }
            }

            *(p+k) = iPivot;

            if ( *(a+k*N+k) != ZERO ) {

                /* --- Block reduction: parallelize the rows loop --- */

                numRows = N - (k+1);

                if ( numRows < numThreads ) {

                    /* Fewer available rows than threads: run serially
                     * Optimized to match serial dls.c inner kernel
                     */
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
                        for (; jj<inner_len; jj++) {
                            *(rr+jj) -= factor * *(rk+jj);
                        }
                    }

                } else {

                    thread_id    = (pthread_t *) malloc( numThreads * sizeof(pthread_t) );
                    numberOfRows = (int *)       malloc( numThreads * sizeof(int) );

                    for (int t=0; t<numThreads; t++) {
                        *(numberOfRows+t) = numRows / numThreads;
                    }
                    for (int t=0; t< numRows % numThreads; t++) {
                        *(numberOfRows+t) = *(numberOfRows+t) + 1;
                    }

                    stopRow = k+1;
                    for (int t=0; t<numThreads; t++) {
                        startRow = stopRow;
                        stopRow  = startRow + *(numberOfRows+t);
                        thread_args          = (struct args *) malloc( sizeof(struct args) );
                        thread_args->N        = N;
                        thread_args->k        = k;
                        thread_args->startRow = startRow;
                        thread_args->stopRow  = stopRow;
                        thread_args->Aptr     = a;
                        pthread_create( thread_id+t, NULL, &dls_thread_worker, thread_args );
                    }
                    for (int t=0; t<numThreads; t++) {
                        pthread_join( *(thread_id+t), NULL );
                    }

                    free(numberOfRows);
                    free(thread_id);
                }

            } else {

                printf( "Element a[%d][%d} = %f\n", k, k, *(a+k*N+k));
                printf( " *** MATRIX A IS SINGULAR *** \n");
                printf( "    -- EXECUTION HALTED --\n");
                exit(1);
            }

        }

        /* --- Forward elimination on b: serial --- */

        for (k=0; k<N-1; k++) {
            tmp = *(b+k);
            *(b+k) = *(b+ *(p+k));
            *(b+ *(p+k)) = tmp;

            for (j=k+1; j<N; j++)
                *(b+j) = *(b+j) - *(b+k) * *(a+N*j+k);
        }

        /* --- Backward substitution: serial --- */

        *(b+N-1) = *(b+N-1) / *(a+N*(N-1)+(N-1));
        for (i=N-2; i>=0; i--) {
            tmp = 0.0;
            for (j=i+1; j<N; j++) {
                tmp = tmp + *(a+i*N+j) * *(b+j);
            }
            *(b+i) = ( *(b+i) - tmp ) / *(a+i*N+i);
        }

        for (i=0; i<N; i++) *(x+i) = *(b+i);

        free(p);

    } else {

        /* ----------------------------------------------------------
         * Branch 2: LU Factorization (strictly diagonally dominant)
         * ---------------------------------------------------------- */

        singular = 1;
        i = 0;
        while ( i<N && singular ) {
            singular = *(a+i*N+i) == ZERO;
            i++;
        }

        if ( singular ) {
            printf( " *** MATRIX A IS SINGULAR *** \n");
            printf( "    -- EXECUTION HALTED -- \n");
            exit(1);
        }

        for (k=0; k<N-1; k++) {

            /* --- LU factorization inner loop: parallelize the rows loop --- */

            numRows = N - (k+1);

            if ( numRows < numThreads ) {

                /* Fewer available rows than threads: run serially
                 * Optimized to match serial dls.c LU inner kernel
                 */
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
                    for (; jj<inner_len; jj++) {
                        *(rr+jj) -= factor * *(rk+jj);
                    }
                }

            } else {

                thread_id    = (pthread_t *) malloc( numThreads * sizeof(pthread_t) );
                numberOfRows = (int *)       malloc( numThreads * sizeof(int) );

                for (int t=0; t<numThreads; t++) {
                    *(numberOfRows+t) = numRows / numThreads;
                }
                for (int t=0; t< numRows % numThreads; t++) {
                    *(numberOfRows+t) = *(numberOfRows+t) + 1;
                }

                stopRow = k+1;
                for (int t=0; t<numThreads; t++) {
                    startRow = stopRow;
                    stopRow  = startRow + *(numberOfRows+t);
                    thread_args          = (struct args *) malloc( sizeof(struct args) );
                    thread_args->N        = N;
                    thread_args->k        = k;
                    thread_args->startRow = startRow;
                    thread_args->stopRow  = stopRow;
                    thread_args->Aptr     = a;
                    pthread_create( thread_id+t, NULL, &dls_thread_worker, thread_args );
                }
                for (int t=0; t<numThreads; t++) {
                    pthread_join( *(thread_id+t), NULL );
                }

                free(numberOfRows);
                free(thread_id);
            }
        }

        /* --- Forward substitution Ly=b: serial --- */

        for (k=0; k<N-1; k++) {
            for (j=k+1; j<N; j++)
                *(b+j) = *(b+j) - *(b+k) * *(a+N*j+k);
        }

        /* --- Backward substitution Ux=y: serial --- */

        *(b+N-1) = *(b+N-1) / *(a+N*(N-1)+(N-1));
        for (i=N-2; i>=0; i--) {
            tmp = 0.0;
            for (j=i+1; j<N; j++) {
                tmp = tmp + *(a+i*N+j) * *(b+j);
            }
            *(b+i) = ( *(b+i) - tmp ) / *(a+i*N+i);
        }

        for (i=0; i<N; i++) *(x+i) = *(b+i);
    }
}


void *dls_thread_worker( void *arg ) {

    /* Each thread handles its assigned slice of rows [startRow, stopRow)
     * for the current wavefront step k.
     * Reads pivot row k (read-only), writes only to its own assigned rows.
     * No mutex needed: no two threads write to the same memory location.
     */

    struct args *thread_args = (struct args *) arg;

    int rows, rows2;
    int N, k, startRow, stopRow;
    double *a;

    N        = thread_args->N;
    k        = thread_args->k;
    startRow = thread_args->startRow;
    stopRow  = thread_args->stopRow;
    a        = thread_args->Aptr;

    /* Optimized inner kernel to match serial dls.c,
     * restricted to this thread's row slice.
     */
    double *row_k    = a + k*N;
    double pivot_inv = 1.0 / *(a + k*N + k);

    for (rows=startRow; rows<stopRow; rows++) {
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
        for (; jj<inner_len; jj++) {
            *(rr+jj) -= factor * *(rk+jj);
        }
    }

    free(thread_args);
    pthread_exit(NULL);
}


int strictlyDiagonallyDominant( int N, double *a ) {

    double sum;
    int i, testPassed, row;

    testPassed = 1;
    row = 0;
    sum = 0.0;
    for (row=0; row<N; row++) {
        if (testPassed) {
            sum = 0.0;
            for (i=0; i<N; i++) sum += *(a+row*N+i);
            sum -= fabs(*(a+row*N+row));
            testPassed = fabs(*(a+row*N+row)) > sum;
        }
    }

    return testPassed;
}

