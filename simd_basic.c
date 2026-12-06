#include "common.h"
 
/* Вектор из 4 чисел float (128 бит = один регистр XMM) */
typedef float v4sf __attribute__((vector_size(16)));
/* То же, но адрес в памяти может быть любым (не обязательно кратным 16) */
typedef float v4sf_u __attribute__((vector_size(16), aligned(4), may_alias));
 
#define BK 128
#define BJ 256
 
void matmul(float *C, const float *A, const float *B, int n) {
    memset(C, 0, (size_t)n * n * sizeof(float));
    for (int jj = 0; jj < n; jj += BJ) {
        int je = jj + BJ < n ? jj + BJ : n;
        for (int kk = 0; kk < n; kk += BK) {
            int ke = kk + BK < n ? kk + BK : n;
            for (int i = 0; i < n; i++)
                for (int k = kk; k < ke; k++) {
                    float aik = A[(size_t)i * n + k];
                    v4sf va = {aik, aik, aik, aik};      /* [aik|aik|aik|aik] */
                    int j = jj;
                    for (; j + 4 <= je; j += 4) {
                        v4sf_u *pc = (v4sf_u *)&C[(size_t)i * n + j];
                        v4sf_u *pb = (v4sf_u *)&B[(size_t)k * n + j];
                        *pc += va * *pb;                 /* 4 умножения и 4 сложения */
                    }
                    for (; j < je; j++)                  /* хвост, если n не кратно 4 */
                        C[(size_t)i * n + j] += aik * B[(size_t)k * n + j];
                }
        }
    }
}
 
int main(int argc, char **argv) { return run(argc, argv); }
