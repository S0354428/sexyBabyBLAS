#include <stdlib.h>
#ifdef __cplusplus
extern "C" {
#endif
    void mmm_( int *threads, int *len,  double *a, double *b, double*c );
#ifdef __cplusplus
    }
#endif

/*  S E R I A L   C O D E  */

void mmm_( int *threads, int *len,  double *a, double *b, double *c ){

/* in serial code, *threads not used. It is retained here so the code can be called
 * identically to the threaded methods.
 */

    int i, j, k;
    int veclen = *len;
    
#if defined(OPTIM)

    const int N = veclen;
    const int BLOCK = 64;
    int ii, jj, kk;

    for (i = 0; i < N; ++i)
        for (j = 0; j < N; ++j)
            c[i*N + j] = 0.0;

    for (ii = 0; ii < N; ii += BLOCK) {
        int iimax = (ii + BLOCK > N) ? N : ii + BLOCK;

        for (kk = 0; kk < N; kk += BLOCK) {
            int kkmax = (kk + BLOCK > N) ? N : kk + BLOCK;

            for (jj = 0; jj < N; jj += BLOCK) {
                int jjmax = (jj + BLOCK > N) ? N : jj + BLOCK;

                for (i = ii; i < iimax; ++i) {
                    for (j = jj; j < jjmax; ++j) {

                        double cij = c[i*N + j];

                        int rem = (kkmax - kk) % 8;

                        for (k = kk; k < kk + rem; ++k)
                            cij += a[i*N + k] * b[k*N + j];

                        for (k = kk + rem; k + 7 < kkmax; k += 8) {
                            cij += a[i*N + k    ] * b[(k    )*N + j]
                                 + a[i*N + k + 1] * b[(k + 1)*N + j]
                                 + a[i*N + k + 2] * b[(k + 2)*N + j]
                                 + a[i*N + k + 3] * b[(k + 3)*N + j]
                                 + a[i*N + k + 4] * b[(k + 4)*N + j]
                                 + a[i*N + k + 5] * b[(k + 5)*N + j]
                                 + a[i*N + k + 6] * b[(k + 6)*N + j]
                                 + a[i*N + k + 7] * b[(k + 7)*N + j];
                        }

                        c[i*N + j] = cij;
                    }
                }
            }
        }
    }

#else

#ifdef STRIP8
    const int stride = 8;

    mod = veclen % stride;

    /* initialize C to 0 */
    for (i = 0; i < veclen; i++) {
        for (j = 0; j < veclen; j++) {
            *(c + (i*veclen + j)) = 0.0;
        }
    }

    /* scalar part: handle the first 'mod' columns of A/B */
    for (i = 0; i < veclen; i++) {
        for (k = 0; k < mod; k++) {
            for (j = 0; j < veclen; j++) {
                *(c + (i*veclen + j)) +=
                    *(a + (i*veclen + k)) * *(b + (k*veclen + j));
            }
        }

        /* unrolled part: k in steps of 8, j innermost */
        for (k = mod; k < veclen; k += stride) {
            for (j = 0; j < veclen; j++) {
                *(c + (i*veclen + j)) +=
                      *(a + (i*veclen + k    )) * *(b + ((k    )*veclen + j))
                    + *(a + (i*veclen + k + 1)) * *(b + ((k + 1)*veclen + j))
                    + *(a + (i*veclen + k + 2)) * *(b + ((k + 2)*veclen + j))
                    + *(a + (i*veclen + k + 3)) * *(b + ((k + 3)*veclen + j))
                    + *(a + (i*veclen + k + 4)) * *(b + ((k + 4)*veclen + j))
                    + *(a + (i*veclen + k + 5)) * *(b + ((k + 5)*veclen + j))
                    + *(a + (i*veclen + k + 6)) * *(b + ((k + 6)*veclen + j))
                    + *(a + (i*veclen + k + 7)) * *(b + ((k + 7)*veclen + j));
            }
        }
    }

#elif STRIP4
const int stride = 4;

mod = veclen % stride;

for (i=0; i<veclen; i++) {
    for (j=0; j<veclen; j++) {
       *(c+(i*veclen+j)) = 0.0;
       for (k=0;k<mod;k++){
          *(c+(i*veclen+j)) += *(a+(i*veclen+k)) * *(b+(k*veclen+j));
       }
       for (k=mod;k<veclen;k+=stride) {
          *(c+(i*veclen+j)) += *(a+(i*veclen+k  )) * *(b+( k   *veclen+j))
                             + *(a+(i*veclen+k+1)) * *(b+((k+1)*veclen+j))
                             + *(a+(i*veclen+k+2)) * *(b+((k+2)*veclen+j))
                             + *(a+(i*veclen+k+3)) * *(b+((k+3)*veclen+j));
       }
       }
    }

#else

    for (i=0; i<veclen; i++) {
        for (j=0; j<veclen; j++) {
            *(c+(i*veclen+j)) = 0.0;
            for (k=0;k<veclen;k++){
                *(c+(i*veclen+j)) += *(a+(i*veclen+k)) * *(b+(k*veclen+j));
            }
        }
    }

#endif

#endif //optim
}

