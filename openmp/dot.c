#ifdef __cplusplus
extern "C" {
#endif
	double dot_( int *threads, int *len, double *va, double *vb );
#ifdef __cplusplus
}
#endif

/*  O p e n M P     C O D E  */
#include <omp.h>

double dot_( int *threads, int *len, double *va, double *vb ) {

	int i;
	int veclen = *len;
	double totalSum = 0.0;

	omp_set_num_threads(*threads);

#pragma omp parallel shared(veclen, va, vb) reduction(+:totalSum)
	{
#pragma omp for
		for (i = 0; i < veclen; i++) {
			totalSum += *(va + i) * *(vb + i);
		}
	}

	return totalSum;
}

