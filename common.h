#ifndef COMMON_H
#define COMMON_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
 
/* Реализуется отдельно в каждой программе: C = A * B (матрицы n x n, построчно) */
void matmul(float *C, const float *A, const float *B, int n);
 
static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}
 
static float *alloc_mat(int n) {
    void *p = NULL;
    if (posix_memalign(&p, 64, (size_t)n * n * sizeof(float)) != 0) {
        fprintf(stderr, "Нет памяти\n");
        exit(1);
    }
    return (float *)p;
}
 
/* X = A^{-1} по формуле (I + R + R^2 + ... + R^{M-1}) * B */
static void invert(const float *A, float *X, int n, int M) {
    size_t nn = (size_t)n * n;
    float *B = alloc_mat(n), *R = alloc_mat(n), *S = alloc_mat(n);
    float *P = alloc_mat(n), *T = alloc_mat(n);
 
    /* нормы: ||A||_1 - макс. сумма по столбцам, ||A||_inf - по строкам */
    double *col = calloc(n, sizeof(double));
    double n1 = 0, ninf = 0;
    for (int i = 0; i < n; i++) {
        double row = 0;
        for (int j = 0; j < n; j++) {
            double v = fabs(A[(size_t)i * n + j]);
            row += v;
            col[j] += v;
        }
        if (row > ninf) ninf = row;
    }
    for (int j = 0; j < n; j++) if (col[j] > n1) n1 = col[j];
    free(col);
 
    /* B = A^T / (||A||_1 * ||A||_inf) */
    float s = (float)(1.0 / (n1 * ninf));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            B[(size_t)i * n + j] = A[(size_t)j * n + i] * s;
 
    /* R = I - B*A */
    matmul(T, B, A, n);
    for (size_t k = 0; k < nn; k++) R[k] = -T[k];
    for (int i = 0; i < n; i++) R[(size_t)i * n + i] += 1.0f;
 
    /* S = I, P = I */
    memset(S, 0, nn * sizeof(float));
    memset(P, 0, nn * sizeof(float));
    for (int i = 0; i < n; i++) S[(size_t)i * n + i] = P[(size_t)i * n + i] = 1.0f;
 
    /* ряд: P = P*R, S += P */
    for (int m = 1; m < M; m++) {
        matmul(T, P, R, n);
        float *tmp = P; P = T; T = tmp;
        for (size_t k = 0; k < nn; k++) S[k] += P[k];
    }
 
    /* X = S * B */
    matmul(X, S, B, n);
 
    free(B); free(R); free(S); free(P); free(T);
}
 
/* argv: N M [check] */
static int run(int argc, char **argv) {
    int n = argc > 1 ? atoi(argv[1]) : 4;
    int M = argc > 2 ? atoi(argv[2]) : 10;
    int check = argc > 3;
 
    float *A = alloc_mat(n), *X = alloc_mat(n);
    srand(12345);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            A[(size_t)i * n + j] = rand() / (float)RAND_MAX + (i == j ? (float)n : 0.0f);
 
    double t0 = now();
    invert(A, X, n, M);
    double t1 = now();
    printf("N=%d M=%d  time = %.3f s\n", n, M, t1 - t0);
 
    if (check) {  /* проверка: max |A*X - I| */
        float *T = alloc_mat(n);
        matmul(T, A, X, n);
        double err = 0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double e = fabs(T[(size_t)i * n + j] - (i == j ? 1.0 : 0.0));
                if (e > err) err = e;
            }
        printf("max |A*X - I| = %g\n", err);
        if (n <= 6) {
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) printf("%10.5f ", X[(size_t)i * n + j]);
                printf("\n");
            }
        }
        free(T);
    }
    free(A); free(X);
    return 0;
}
#endif
