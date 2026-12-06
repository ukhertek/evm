#include "common.h"
 
/* Вектор из 4 чисел float (128 бит = один регистр XMM) */
typedef float v4sf __attribute__((vector_size(16)));
/* То же, но адрес в памяти может быть любым (не обязательно кратным 16) */
typedef float v4sf_u __attribute__((vector_size(16), aligned(4), may_alias));
 
#define KC 256   /* длина блока по k */
#define MC 64    /* число строк A в блоке (кратно 4) */
#define MR 4     /* строк в микроядре */
#define NR 8     /* столбцов в микроядре (2 вектора по 4 float) */
 
/* Микроядро: C[4 x 8] += A[4 x kc] * Bp[kc x 8].
   Bp упакован: для каждого k лежат подряд 8 значений. */
static void kernel(const float *A, int lda, const float *Bp,
                   float *C, int ldc, int kc)
{
    /* 8 накопителей: блок C 4x8 целиком живёт в регистрах */
    v4sf c00 = {0,0,0,0}, c01 = {0,0,0,0};
    v4sf c10 = {0,0,0,0}, c11 = {0,0,0,0};
    v4sf c20 = {0,0,0,0}, c21 = {0,0,0,0};
    v4sf c30 = {0,0,0,0}, c31 = {0,0,0,0};
 
    const float *a0 = A;
    const float *a1 = A + lda;
    const float *a2 = A + 2 * (size_t)lda;
    const float *a3 = A + 3 * (size_t)lda;
 
    for (int k = 0; k < kc; k++) {
        const v4sf *b = (const v4sf *)(Bp + 8 * k);   /* упакованный B выровнен */
        v4sf b0 = b[0], b1 = b[1];                    /* 8 чисел строки B */
        float x;
 
        x = a0[k]; v4sf s0 = {x, x, x, x};
        c00 += s0 * b0;  c01 += s0 * b1;
        x = a1[k]; v4sf s1 = {x, x, x, x};
        c10 += s1 * b0;  c11 += s1 * b1;
        x = a2[k]; v4sf s2 = {x, x, x, x};
        c20 += s2 * b0;  c21 += s2 * b1;
        x = a3[k]; v4sf s3 = {x, x, x, x};
        c30 += s3 * b0;  c31 += s3 * b1;
    }
 
    /* один раз прибавляем накопленное к C в памяти */
    float *r0 = C, *r1 = C + ldc, *r2 = C + 2 * (size_t)ldc, *r3 = C + 3 * (size_t)ldc;
    *(v4sf_u *)r0       += c00;  *(v4sf_u *)(r0 + 4) += c01;
    *(v4sf_u *)r1       += c10;  *(v4sf_u *)(r1 + 4) += c11;
    *(v4sf_u *)r2       += c20;  *(v4sf_u *)(r2 + 4) += c21;
    *(v4sf_u *)r3       += c30;  *(v4sf_u *)(r3 + 4) += c31;
}
 
void matmul(float *C, const float *A, const float *B, int n)
{
    memset(C, 0, (size_t)n * n * sizeof(float));
 
    int nj = n - n % NR;   /* число столбцов, покрытых микроядром */
    int ni = n - n % MR;   /* число строк, покрытых микроядром   */
 
    void *p = NULL;
    size_t bsz = (size_t)KC * (nj > 0 ? nj : NR) * sizeof(float);
    if (posix_memalign(&p, 64, bsz) != 0) { fprintf(stderr, "Нет памяти\n"); exit(1); }
    float *Bp = (float *)p;
 
    for (int kk = 0; kk < n; kk += KC) {
        int kc = (kk + KC < n) ? KC : n - kk;
 
        /* упаковка B[kk..kk+kc) по панелям шириной 8 */
        for (int jp = 0; jp < nj; jp += NR) {
            float *dst = Bp + (size_t)jp * kc;
            for (int k = 0; k < kc; k++) {
                const float *src = &B[(size_t)(kk + k) * n + jp];
                *(v4sf *)(dst + 8 * k)     = *(const v4sf_u *)src;
                *(v4sf *)(dst + 8 * k + 4) = *(const v4sf_u *)(src + 4);
            }
        }
 
        /* основная часть: блоки микроядер */
        for (int ii = 0; ii < ni; ii += MC) {
            int ie = (ii + MC < ni) ? ii + MC : ni;
            for (int jp = 0; jp < nj; jp += NR)
                for (int i = ii; i < ie; i += MR)
                    kernel(&A[(size_t)i * n + kk], n, Bp + (size_t)jp * kc,
                           &C[(size_t)i * n + jp], n, kc);
        }
 
        /* хвосты (если n не кратно 4 или 8): обычный код */
        for (int i = 0; i < ni; i++)                 /* правые столбцы */
            for (int k = kk; k < kk + kc; k++) {
                float aik = A[(size_t)i * n + k];
                for (int j = nj; j < n; j++)
                    C[(size_t)i * n + j] += aik * B[(size_t)k * n + j];
            }
        for (int i = ni; i < n; i++)                 /* нижние строки целиком */
            for (int k = kk; k < kk + kc; k++) {
                float aik = A[(size_t)i * n + k];
                for (int j = 0; j < n; j++)
                    C[(size_t)i * n + j] += aik * B[(size_t)k * n + j];
            }
    }
    free(Bp);
}
 
int main(int argc, char **argv) { return run(argc, argv); }
