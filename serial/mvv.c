//Following Dr.Pounds general structure from vvm.c
#ifdef __cplusplus
extern "C" {
#endif
	//(num_threads, N, mat, vec, vresults)
       void mvv_(int *threads, int *len, double *mat, double *vec, double *vres);
#ifdef __cplusplus
}
#endif

//Serial Code
void mvv_(int *threads, int*len, double *mat, double *vec, double *vres){

	int i, j;
	int veclen = *len;
	int mod;

	//Following Dr. Pounds unrolling optimizations
	//unrolling by 8
#ifdef STRIP8
	const int stride = 8;

	mod = veclen % stride;

	for(i = 0; i<veclen; i++){
	  *(vres+i) = 0.0;
	  for(j = 0; j< mod; j++){
            *(vres+i) += *(mat+(i*veclen+j)) * *(vec+j);
          }
	  for(j = mod; j < veclen; j+= stride){
	    *(vres+i) += *(mat+(i*veclen+j  )) * *(vec+j)
                          + *(mat+(i*veclen+j+1)) * *(vec+j+1)
                          + *(mat+(i*veclen+j+2)) * *(vec+j+2)
                          + *(mat+(i*veclen+j+3)) * *(vec+j+3)
                          + *(mat+(i*veclen+j+4)) * *(vec+j+4)
                          + *(mat+(i*veclen+j+5)) * *(vec+j+5)
                          + *(mat+(i*veclen+j+6)) * *(vec+j+6)
                          + *(mat+(i*veclen+j+7)) * *(vec+j+7);

	  }

	}

	//Unrolling by four
#elif STRIP4
        const int stride = 4;

        mod = veclen % stride;

        for(i = 0; i<veclen; i++){
          *(vres+i) = 0.0;
	  for(j = 0; j< mod; j++){
	    *(vres+i) += *(mat+(i*veclen+j)) * *(vec+j); 
	  } 
          for(j = mod; j < veclen; j+= stride){
            *(vres+i) += *(mat+(i*veclen+j  )) * *(vec+j)
                          + *(mat+(i*veclen+j+1)) * *(vec+j+1)
                          + *(mat+(i*veclen+j+2)) * *(vec+j+2)
                          + *(mat+(i*veclen+j+3)) * *(vec+j+3);

          }

        }


#else
	//Normal no optimizations matrix vector multiplication
	for(i = 0; i < veclen; i++){
	  *(vres + i) = 0.0;
	  for(j = 0; j < veclen; j++){
	    *(vres+i) += *(mat+(i*veclen+j)) * *(vec+j);
	  }


	}

#endif

}
