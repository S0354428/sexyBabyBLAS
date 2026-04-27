/**************************************************************
 *
 * A Vector-vector multiplication function designed
 * to work optimally over a given number of threads using
 * the POSIX Threads library (pthreads)
 *
 * With the help of - 
 * Prof. Andrew J. Pounds, Ph.D.
 * Mercer University
 * 
 * Luis Antonio Santana Jr
 *
 **************************************************************/

#ifdef __cplusplus
extern "C" {
#endif
	void vvm_( int *threads, int *len,  double *a, double *b, double *ma );
#ifdef __cplusplus
}
#endif

#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>

/* Function prototypes */

void *vvm_thread_worker(void *arg);

/* Struct for passing data to thread functions */

struct args {
	int N;
	int startRow;
	int stopRow;
	double *VAptr;
	double *VBptr;
	double *MAptr;
};

void vvm_(int *threads, int *len, double *va, double *vb, double *ma){

	int numThreads = *threads;
	int veclen     = *len;
	int *numberOfRows;
	int startRow, stopRow;
	pthread_t  *thread_id;
	struct args *thread_args;

	//If there are fewer dimensions than threads, do a simple
	//single threaded tensor product

	if (veclen < numThreads){

		for(int i =0; i < veclen; i++){

			for(int j = 0; j < veclen; j++){

				*(ma + (veclen*i) + j) = *(va + i) * *(vb + j);

			}

		}


	}

	else{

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
			thread_args->VAptr    = va;
			thread_args->VBptr    = vb;
			thread_args->MAptr    = ma;
			pthread_create( thread_id + i, NULL, &vvm_thread_worker, thread_args );
		}

		/* Join all threads */
		for (int i = 0; i < numThreads; i++) {
			pthread_join( *(thread_id + i), NULL );
		}

		free( numberOfRows );
		free( thread_id );
	}

	/* END OF VVM */
}

void *vvm_thread_worker( void *arg ) {

	//fix for compiling
	struct args *thread_args = (struct args *)arg;

	int i, j;
	int N, rowStart, rowStop;
	double *va, *vb, *ma;

	/* Unpack the thread_args struct into normal variables */
	N        = thread_args->N;
	rowStart = thread_args->startRow;
	rowStop  = thread_args->stopRow;
	va       = thread_args->VAptr;
	vb       = thread_args->VBptr;
	ma       = thread_args->MAptr;

	/* Process the rows for which this thread is responsible */
	for (i = rowStart; i < rowStop; i++) {
		for (j = 0; j < N; j++) {
			*(ma + (N*i) + j) = *(va+i) * *(vb+j);
		}
	}

	free( thread_args );
	pthread_exit( NULL );
}
