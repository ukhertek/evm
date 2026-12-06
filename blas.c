#include "common.h"
#include <cblas.h>
 
void matmul(float *C, const float *A, const float *B, int n) {
    cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                n, n, n, 1.0f, A, n, B, n, 0.0f, C, n);
}
 
int main(int argc, char **argv) { return run(argc, argv); }

