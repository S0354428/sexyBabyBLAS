/* Emulating Dr. Pounds, PhD program of pthread mmm.c
 *
 * An iterative linear solver (Jacobi method) designed to work
 * optimally over a given number of threads using the POSIX
 * Threads Library (pThreads)
 *
 * With the great assistance of Dr. Pounds, PhD.
 * Luis Antonio Santana Jr, Undergrad
 * Mercer University
 * Spring 2026
 *
 * HPC NOTE: threads are created ONCE and reused across all Jacobi
 * iterations via pthread_barrier_t synchronization. This avoids
 * the overhead of pthread_create/pthread_join inside the while loop
 * which would otherwise cost thousands of thread spawns.
 */

#ifdef __cplusplus
extern "C" {
#endif
	void ils_( int *threads, int *len, double *a, double *b, double *x );
#ifdef __cplusplus
}
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>

/* Forward declarations of helper functions (same as serial) */
void  dls_( int *threads, int *len, double *a, double *b, double *x );
int   zerosAlongDiagonal( int N, double *a );
int   converged( int N, double *a, double *b );

/* Function prototype for worker */
void *ils_thread_worker( void *arg );

/* ---------------------------------------------------------------
 * Barrier: used to synchronize all threads at the end of each
 * Jacobi iteration before the main thread checks convergence.
 * --------------------------------------------------------------- */
static pthread_barrier_t ils_barrier;

/* Struct for passing data to thread functions */
struct args {
	int N;
	int startRow;
	int stopRow;
	double *Aptr;
	double *Bptr;
	double *Xptr;
	double *X0ptr;
	int    *iterationPtr;   /* points to main thread's iteration counter  */
	int    *donePtr;        /* points to main thread's done flag           */
	int     ITERATION_MAX;
};


void ils_( int *threads, int *len, double *a, double *b, double *x ) {

	int i, N, iteration;
	int ITERATION_MAX = 2000;
	double *x0;

	int numThreads = *threads;
	N = *len;

	int *numberOfRows;
	int startRow, stopRow;
	pthread_t  *thread_id;
	struct args *thread_args;

	/* The iterative Jacobi method will fail if there are zeros along
	 * the diagonal -- fall back to direct solver if so              */
	if ( !zerosAlongDiagonal( N, a ) ) {

		/* Allocate temporary vector x0 for previous iteration values */
		x0 = malloc( N * sizeof(double) );

		/* Initialize x to zero */
		for (i = 0; i < N; i++) *(x+i)  = 0.0;

		/* Fill x0 with b so initial convergence test fails */
		for (i = 0; i < N; i++) *(x0+i) = *(b+i);

		ITERATION_MAX = fmax( ITERATION_MAX, N/3 );

		/* -------------------------------------------------------
		 * Shared convergence control variables.
		 * Workers read these each iteration to know when to stop.
		 * Main thread writes them after each convergence check.
		 * ------------------------------------------------------- */
		iteration  = 0;
		int done   = 0;   /* set to 1 by main thread when converged or max hit */

		/* Initialize the barrier for numThreads workers + 1 main thread */
		pthread_barrier_init( &ils_barrier, NULL, numThreads + 1 );

		/* --- Determine row decomposition --- */
		thread_id    = (pthread_t *) malloc( numThreads * sizeof(pthread_t) );
		numberOfRows = (int *)       malloc( numThreads * sizeof(int) );

		for (int t = 0; t < numThreads; t++) {
			*(numberOfRows+t) = N / numThreads;
		}
		for (int t = 0; t < N % numThreads; t++) {
			*(numberOfRows+t) = *(numberOfRows+t) + 1;
		}

		/* --- Spawn threads ONCE --- */
		stopRow = 0;
		for (int t = 0; t < numThreads; t++) {
			startRow = stopRow;
			stopRow  = startRow + *(numberOfRows+t);
			thread_args = (struct args *) malloc( sizeof(struct args) );
			thread_args->N             = N;
			thread_args->startRow      = startRow;
			thread_args->stopRow       = stopRow;
			thread_args->Aptr          = a;
			thread_args->Bptr          = b;
			thread_args->Xptr          = x;
			thread_args->X0ptr         = x0;
			thread_args->iterationPtr  = &iteration;
			thread_args->donePtr       = &done;
			thread_args->ITERATION_MAX = ITERATION_MAX;
			pthread_create( thread_id+t, NULL, &ils_thread_worker, thread_args );
		}

		/* --- Main thread drives the iteration loop --- */
		while ( !converged(N, x, x0) && iteration < ITERATION_MAX ) {

			/* Copy current x into x0 before workers compute new x */
			for (i = 0; i < N; i++) *(x0+i) = *(x+i);

			iteration++;

			/* BARRIER 1: release workers to compute this iteration */
			pthread_barrier_wait( &ils_barrier );

			/* BARRIER 2: wait for all workers to finish this iteration */
			pthread_barrier_wait( &ils_barrier );

			/* Main thread now checks convergence at top of while loop */
		}

		/* Signal workers to exit */
		done = 1;
		pthread_barrier_wait( &ils_barrier );  /* let workers see done=1 and exit */
		pthread_barrier_wait( &ils_barrier );  /* wait for them to finish exiting  */

		/* Join all threads */
		for (int t = 0; t < numThreads; t++) {
			pthread_join( *(thread_id+t), NULL );
		}

		pthread_barrier_destroy( &ils_barrier );
		free( numberOfRows );
		free( thread_id );
		free( x0 );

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


void *ils_thread_worker( void *arg ) {

	struct args *thread_args = (struct args *) arg;

	int i, j, N, rowStart, rowStop, ITERATION_MAX;
	double sum1, sum2;
	double *a, *b, *x, *x0;
	int *donePtr;

	N             = thread_args->N;
	rowStart      = thread_args->startRow;
	rowStop       = thread_args->stopRow;
	a             = thread_args->Aptr;
	b             = thread_args->Bptr;
	x             = thread_args->Xptr;
	x0            = thread_args->X0ptr;
	donePtr       = thread_args->donePtr;
	ITERATION_MAX = thread_args->ITERATION_MAX;

	free( thread_args );

	/* Worker loop -- mirrors the main thread's while loop */
	while (1) {

		/* BARRIER 1: wait for main thread to signal start of iteration */
		pthread_barrier_wait( &ils_barrier );

		/* Check if main thread signaled we are done */
		if ( *donePtr ) {
			pthread_barrier_wait( &ils_barrier );  /* match main thread's second barrier */
			pthread_exit( NULL );
		}

		/* Compute new x values for our assigned rows
		 * Reads only from x0 (previous iteration), writes only to x.
		 * No mutex needed -- each thread owns distinct rows of x.    */
		for (i = rowStart; i < rowStop; i++) {
			sum1 = 0.0;
			for (j = 0; j < i-1; j++)
				sum1 += *(a+i*N+j) * *(x0+j);
			sum2 = 0.0;
			for (j = i+1; j < N; j++)
				sum2 += *(a+i*N+j) * *(x0+j);
			*(x+i) = ( *(b+i) - sum1 - sum2 ) / *(a+i*N+i);
		}

		/* BARRIER 2: signal main thread that this iteration is done */
		pthread_barrier_wait( &ils_barrier );
	}
}


/* ---------------------------------------------------------------
 * Helper functions -- identical to serial ils.c
 * --------------------------------------------------------------- */

int zerosAlongDiagonal( int N, double *a ) {
	double ZERO = 0.0;
	int i, foundZero;
	foundZero = 0;
	for (i = 0; i < N; i++) {
		if (!foundZero)
			foundZero = fabs(*(a+i*N+i)) == ZERO;
	}
	return foundZero;
}

int converged( int N, double *a, double *b ) {
	double const TOL = 5.0e-15;
	double sum, maxb;
	int i;
	maxb = *(b+0);
	sum  = 0.0;
	for (i = 0; i < N; i++) {
		maxb = fmax( maxb, fabs(*(b+i)) );
		sum += (*(a+i)-*(b+i)) * (*(a+i)-*(b+i));
	}
	sum = sqrt(sum);
	return (sum/maxb < TOL);
}
