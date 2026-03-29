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
	double dot = 0.0;

	int alength = *len;

	for(i = 0; i < alength; i++){
	    dot += *(va+i) * *(vb+i);
	  }

	return dot;

}
