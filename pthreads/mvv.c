/* Emulating Dr. Pounds, PhD program of pthread mmm.c
 *
 * A matrix-vector multiplication designed to work optimally
 * over a given number of threads using the POSIX Threads
 * Library (pThreads)
 *
 * With the great assistance of Dr. Pounds, PhD.
 * Luis Antonio Santana Jr, Undergrad
 * Mercer University
 * Spring 2026
 */

#ifdef __cplusplus
extern "C" {
#endif
	void mvv_( int *threads, int *len, double *mat, double *vec, double *vres );
#ifdef __cplusplus
}
#endif

#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>

/* Function prototypes */
void *mvv_thread_worker(void *arg);

/* Struct for passing data to thread functions */
struct args {
	int N;
	int startRow;
	int stopRow;
	double *MATptr;
	double *VECptr;
	double *VRESptr;
};

void mvv_( int *threads, int *len, double *mat, double *vec, double *vres ){

	int numThreads = *threads;
	int veclen     = *len;
	int *numberOfRows;
	int startRow, stopRow;
	pthread_t  *thread_id;
	struct args *thread_args;

	/* if there are fewer dimensions than threads, do a simple
	 * single-threaded matrix vector multiplication            */
	if ( veclen < numThreads ) {
		for (int i = 0; i < veclen; i++) {
			*(vres + i) = 0.0;
			for (int j = 0; j < veclen; j++) {
				*(vres + i) += *(mat + (i*veclen + j)) * *(vec + j);
			}
		}
	}

	else {

		/* Malloc an array to keep up with thread id's for each thread */
		thread_id = (pthread_t *) malloc( numThreads * sizeof(pthread_t) );

		/* Malloc an array to keep up with how many rows each thread works on */
		numberOfRows = (int *) malloc( numThreads * sizeof(int) );

		/* Determine the number of rows over which each thread will work */
		for (int i = 0; i < numThreads; i++) {
			*(numberOfRows + i) = veclen / numThreads;
		}
		for (int i = 0; i < veclen % numThreads; i++) {
			*(numberOfRows + i) = *(numberOfRows + i) + 1;
		}

		/* Pack the struct and create each thread */
		stopRow = 0;
		for (int i = 0; i < numThreads; i++) {
			startRow = stopRow;
			stopRow  = startRow + *(numberOfRows + i);
			thread_args = (struct args *) malloc( sizeof(struct args) );
			thread_args->N        = veclen;
			thread_args->startRow = startRow;
			thread_args->stopRow  = stopRow;
			thread_args->MATptr   = mat;
			thread_args->VECptr   = vec;
			thread_args->VRESptr  = vres;
			pthread_create( thread_id + i, NULL, &mvv_thread_worker, thread_args );
		}

		/* Join all threads */
		for (int i = 0; i < numThreads; i++) {
			pthread_join( *(thread_id + i), NULL );
		}

		free( numberOfRows );
		free( thread_id );
	}

	/* END OF MVV */
}

void *mvv_thread_worker( void *arg ) {

	//fix for compiling
	struct args *thread_args = (struct args *)arg;

	int i, j;
	int N, rowStart, rowStop;
	double *mat, *vec, *vres;

	/* Unpack the thread_args struct into normal variables */
	N        = thread_args->N;
	rowStart = thread_args->startRow;
	rowStop  = thread_args->stopRow;
	mat      = thread_args->MATptr;
	vec      = thread_args->VECptr;
	vres     = thread_args->VRESptr;

	/* Process the rows for which this thread is responsible */
	for (i = rowStart; i < rowStop; i++) {
		*(vres + i) = 0.0;
		for (j = 0; j < N; j++) {
			*(vres + i) += *(mat + (i*N + j)) * *(vec + j);
		}
	}

	free( thread_args );
	pthread_exit( NULL );
}
