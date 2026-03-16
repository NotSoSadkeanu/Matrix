#include "s21_matrix.h"

int s21_sub_matrix(matrix_t *A, matrix_t *B, matrix_t *result) {
  if (!A || !A->matrix || A->rows <= 0 || A->columns <= 0 || !B || !B->matrix ||
      B->rows <= 0 || B->columns <= 0 || !result) {
    return INCORRECT_MATRIX;
  }

  if (A->rows != B->rows || A->columns != B->columns) {
    return CALCULATION_ERROR;
  }

  int create_result = s21_create_matrix(A->rows, A->columns, result);
  if (create_result != OK || !result->matrix) {
    return MEMORY_FAILED;
  }

  for (int i = 0; i < A->rows; i++) {
    for (int j = 0; j < A->columns; j++) {
      result->matrix[i][j] = A->matrix[i][j] - B->matrix[i][j];
    }
  }

  return OK;
}
