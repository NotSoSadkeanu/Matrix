#include "s21_matrix.h"

int s21_mult_matrix(matrix_t *A, matrix_t *B, matrix_t *result) {
  if (!A || !A->matrix || A->rows == 0 || A->columns == 0 || !B || !B->matrix ||
      B->rows == 0 || B->columns == 0 || !result) {
    return INCORRECT_MATRIX;
  }

  if (A->columns != B->rows) {
    return CALCULATION_ERROR;
  }

  if (s21_create_matrix(A->rows, B->columns, result) != OK) {
    return MEMORY_FAILED;
  }

  if (A->rows == 1 && A->columns == 1 && B->rows == 1 && B->columns == 1) {
    result->matrix[0][0] = A->matrix[0][0] * B->matrix[0][0];
  } else {
    for (int i = 0; i < A->rows; i++) {
      for (int j = 0; j < B->columns; j++) {
        result->matrix[i][j] = 0;
        for (int k = 0; k < A->columns; k++) {
          result->matrix[i][j] += A->matrix[i][k] * B->matrix[k][j];
        }
      }
    }
  }

  return OK;
}
