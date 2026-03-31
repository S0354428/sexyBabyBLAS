#ifdef __cplusplus
extern "C" {
#endif
	void mvv_( int *threads, int *len, double *mat, double *vec, double *vres );
#ifdef __cplusplus
}
#endif

/*  O p e n M P     C O D E  */
#include <omp.h>

void mvv_( int *threads, int *len, double *mat, double *vec, double *vres ) {

	int i, j;
	int veclen = *len;

	omp_set_num_threads(*threads);

#pragma omp parallel shared(veclen, mat, vec, vres) private(i, j)
	{
#pragma omp for
		for (i = 0; i < veclen; i++) {
			*(vres + i) = 0.0;
			for (j = 0; j < veclen; j++) {
				*(vres + i) += *(mat + (i*veclen + j)) * *(vec + j);
			}
		}
	}

}

