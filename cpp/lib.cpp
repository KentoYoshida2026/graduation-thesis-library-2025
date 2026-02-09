#include <fenv.h>
#include <algorithm>

#pragma STDC FENV_ACCESS ON

extern "C" {
    void dgemm_(const char* transa, const char* transb,
                const int* m, const int* n, const int* k,
                const double* alpha, const double* a, const int* lda,
                const double* b, const int* ldb, const double* beta,
                double* c, const int* ldc);
    
    void mul_mat_mat(const double* A, const double* B, double* C, int m, int n, int k, int lda, int ldb, int ldc, int mode) {
        const double alpha = 1.0;
        const double beta  = 0.0;
        const char transa  = 'N', transb = 'N';

        switch (mode) {
            case 0 :
                fesetround(FE_TONEAREST);
                break;
            case 1 :
                fesetround(FE_UPWARD);
                break;
            case 2 :
                fesetround(FE_DOWNWARD);
                break;
        }
        dgemm_(&transa, &transb, &m, &n, &k, &alpha, A, &lda, B, &ldb, &beta, C, &ldc);
    }

    void mul_scal_mat(double constant, double* A, int row, int col, int mode) {
        
        switch (mode) {
            case 0 :
                fesetround(FE_TONEAREST);
                break;
            case 1 :
                fesetround(FE_UPWARD);
                break;
            case 2 :
                fesetround(FE_DOWNWARD);
                break;
        }

        for (int i=0; i<row; i++) {
            for (int j=0; j<col; j++) {
                A[i + j*row] *= constant;
            }
        }
    }

    void add_mat_mat(const double* A, const double* B, double* C, int row, int col, int mode) {

        switch (mode) {
            case 0 :
                fesetround(FE_TONEAREST);
                break;
            case 1 :
                fesetround(FE_UPWARD);
                break;
            case 2 :
                fesetround(FE_DOWNWARD);
                break;
        }

        for (int i=0; i<row; i++) {
            for (int j=0; j<col; j++) {
                C[i + j*row] = A[i + j*row] + B[i + j*row];
            }
        }
    }

    void add_mat_mat_inplace(double* A, const double* B, int row, int col, int lda, int ldb, int mode) {

        switch (mode) {
            case 0 :
                fesetround(FE_TONEAREST);
                break;
            case 1 :
                fesetround(FE_UPWARD);
                break;
            case 2 :
                fesetround(FE_DOWNWARD);
                break;
        }

        for (int j = 0; j < col; j++) {
            for (int i = 0; i < row; i++) {
                A[i + j * lda] += B[i + j * ldb];
            }
        }
    }

    void sub_mat_mat(const double* A, const double* B, double* C, int row, int col, int mode) {

        switch (mode) {
            case 0 :
                fesetround(FE_TONEAREST);
                break;
            case 1 :
                fesetround(FE_UPWARD);
                break;
            case 2 :
                fesetround(FE_DOWNWARD);
                break;
        }

        for (int i=0; i<row; i++) {
            for (int j=0; j<col; j++) {
                C[i + j*row] = A[i + j*row] - B[i + j*row];
            }
        }
    }

    void sub_mat_mat_inplace(double* A, const double* B, int row, int col, int lda, int ldb, int mode) {

        switch (mode) {
            case 0 :
                fesetround(FE_TONEAREST);
                break;
            case 1 :
                fesetround(FE_UPWARD);
                break;
            case 2 :
                fesetround(FE_DOWNWARD);
                break;
        }

        for (int j = 0; j < col; j++) {
            for (int i = 0; i < row; i++) {
                A[i + j * lda] -= B[i + j * ldb];
            }
        }
    }
}