#include "common.h"
 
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
                    for (int j = jj; j < je; j++)
                        C[(size_t)i * n + j] += aik * B[(size_t)k * n + j];
                }
        }
    }
}
 
int main(int argc, char **argv) { return run(argc, argv); }
