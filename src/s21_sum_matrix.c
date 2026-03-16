#include "s21_matrix.h"

int s21_sum_matrix(matrix_t *A, matrix_t *B, matrix_t *result) {
  if (!A || !A->matrix || A->rows == 0 || A->columns == 0 || !B || !B->matrix ||
      B->rows == 0 || B->columns == 0 || A->rows != B->rows ||
      A->columns != B->columns || !result) {
    return CALCULATION_ERROR;
  }

  if (s21_create_matrix(A->rows, A->columns, result) != OK) {
    return MEMORY_FAILED;
  }

  for (int i = 0; i < A->rows; i++) {
    for (int j = 0; j < A->columns; j++) {
      result->matrix[i][j] = A->matrix[i][j] + B->matrix[i][j];
    }
  }

  return OK;
}
