/* Emulating Dr. Pounds, PhD program of pthread mmm.c
 *
 * A dot product of two vectors designed to work optimally
 * over a given number of threads using the POSIX Threads
 * Library (pThreads)
 *
 * With the great assistance of Dr. Pounds, PhD.
 * Luis Antonio Santana Jr, Undergrad
 * Mercer University 
 * Spring 2026
 *
 */ 

#ifdef __cplusplus
extern "C" {
#endif
    double dot_( int *threads, int *len,  double *va, double *vb);
#ifdef __cplusplus
}
#endif

#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>

//Function prototypes

void *dot_thread_worker(void *arg);

//struct for passing data to thread function

struct args {

	int startElem;
	int stopElem;
	double *VAptr;
	double *VBptr;
        double psum; 	

};

double dot_(int *threads, int *len, double *va, double *vb){

	//This function has to break up the data, spawn the processes, 
	//gather the results and clean up after itslef
	

	int numThreads = *threads;
	int veclen = *len;
	int start, stop;
	int *numElem;
	double totalSum = 0.0; 
	pthread_t *thread_id;
	struct args *thread_args; 

	// Parallel work begins. The process is to first determine how to
	// break up the matrix work equitably across teh threads. once this
	// is done the struct is filled with the information and a thread
	// is started using the information. Only the pointers to the
	// memory locations are passed

	//Malloc an array to keep up with thread ids for each thread
	thread_id = (pthread_t *) malloc (numThreads * sizeof(pthread_t));
	numElem = (int *) malloc(numThreads * sizeof(int));
	
	//Here we determine the number of rows over which each thread
	//will work, differs here from mmmm, no NDIM
	

	for(int i = 0; i < numThreads; i ++){

		*(numElem + i) = veclen / numThreads;
	
	}
	for (int i = 0; i < veclen % numThreads; i++){

		*(numElem + i) = *(numElem + i) + 1; 

	}

	//Now that we know the size of our vector chunk each thread will be
	//responsible for, malloc memory for the struct data, pack the
	//struct with teh thread-specific infor o where it is to start
	//and stop processing, and create the thread using this data
	
	stop = 0;

	//Creating threads with information
	for (int i = 0; i < numThreads; i++){

		start = stop;
		stop = start + *(numElem + i);
		thread_args = (struct args *) malloc(sizeof( struct args));

		thread_args->startElem = start; 
                thread_args->stopElem  = stop;
                thread_args->VAptr     = va;
                thread_args->VBptr     = vb;
                thread_args->psum      = 0.0;

		pthread_create(thread_id + i, NULL, &dot_thread_worker, thread_args);
	}
	//Joining all our pthreads to add their partial sums to our total sum
	for(int i = 0; i <numThreads; i++){
		//to store our partial sums returned to a memoral location retval !
		void *retval; 
		pthread_join( *(thread_id + i), &retval);
		//casting our void into a double 
		totalSum += *( (double *) retval);

	}
	free(numElem);
	free(thread_id);

	//returning our total sum
	return totalSum;
	
}

//end of dot -- the memory pointed to by psum should now contain the dot product of va and vb

void *dot_thread_worker( void *arg ){

	//Fix for compiling 
	struct args *thread_args = (struct args *)arg;

	//This is where teh actual work of finding teh dot product happens

	int i; 
	double psum; 
	int startElem;
	int stopElem; 
	double *va, *vb;

	//unpack the thread_args struct into normal variables
	startElem = thread_args->startElem;
	stopElem  = thread_args->stopElem;
	va        = thread_args -> VAptr;
	vb        = thread_args -> VBptr;
	psum      = thread_args -> psum;

        // local restrict pointers to help the compiler
        double * __restrict__ a = va;
        double * __restrict__ b = vb;

        // number of elements this thread is responsible for
        int len = stopElem - startElem;
        int unroll_len = len - (len % 4);

        // starting pointers for this thread's chunk
        double *pa = a + startElem;
        double *pb = b + startElem;

        // accumulators for unrolling
        double acc0 = 0.0;
        double acc1 = 0.0;
        double acc2 = 0.0;
        double acc3 = 0.0;

        // end pointer for unrolled loop
        double *pa_end = pa + unroll_len;

        // unrolled loop using pointer arithmetic only
        while (pa < pa_end) {
                acc0 += *(pa)     * *(pb);
                acc1 += *(pa + 1) * *(pb + 1);
                acc2 += *(pa + 2) * *(pb + 2);
                acc3 += *(pa + 3) * *(pb + 3);

                pa += 4;
                pb += 4;
        }

        // tail loop for remaining elements in this thread's chunk
        while (pa < a + stopElem) {
                acc0 += *(pa) * *(pb);
                pa++;
                pb++;
        }

        psum += acc0 + acc1 + acc2 + acc3;	

	free(thread_args);

	//Sending psum back to dot_
	double *result = (double *) malloc( sizeof(double) );
	*result = psum;

	pthread_exit( (void *) result);


}
