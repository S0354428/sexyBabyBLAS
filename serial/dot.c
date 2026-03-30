//following Dr. Pounds, PhD vvm.c serial code structure

#ifdef __cplusplus
extern "C" {
#endif
	double dot_(int *threads, int *len, double *va, double *vb);
#ifdef __cplusplus
}
#endif

//Computes the dot product of two vectors

double dot_(int *threads, int *len, double *va, double *vb){
	
	int i;
	//Using unrolling to optimize it slightly
	double dot = 0.0, dot1 = 0.0, dot2 = 0.0, dot3 = 0.0;

	int alength = *len;
	int unroll_lim = alength - (alength % 4);

	double * __restrict__ a = va;
	double * __restrict__ b = vb; 

	for(i = 0; i < unroll_lim; i += 4){

                dot  += *(va+i) * *(vb+i);
                dot1 += *(va+i+1) * *(vb+i+1);
                dot2 += *(va+i+2) * *(vb+i+2);
                dot3 += *(va+i+3) * *(vb+i+3);

	}


	for(i = unroll_lim; i < alength; i++){
	    dot += *(va+i) * *(vb+i);
	  }

	return dot + dot1 + dot2 + dot3;

}
