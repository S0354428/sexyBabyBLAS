#ifdef __cplusplus
extern "C" {
#endif
	void vvm_( int *thread, int *len, double *va, double *vb, double *ma );
#ifdef __cplusplus
}
#endif

/*  O p e n M P     C O D E  */
#include <omp.h>

void vvm_( int *thread, int *len, double *va, double *vb, double *ma ) {

	int i, j;
	int alength = *len;

	omp_set_num_threads(*thread);

#pragma omp parallel shared(alength, va, vb, ma) private(i, j)
	{
#pragma omp for
		for (i = 0; i < alength; i++) {
			for (j = 0; j < alength; j++) {
				*(ma + (alength*i) + j) = *(va + i) * *(vb + j);
			}
		}
	}

}

