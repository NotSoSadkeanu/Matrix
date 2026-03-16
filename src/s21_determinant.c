#include "s21_matrix.h"

int s21_determinant(matrix_t *A, double *result) {
  if (!A || !A->matrix || !result) return INCORRECT_MATRIX;
  if (A->rows != A->columns) return CALCULATION_ERROR;

  matrix_t A_double;
  if (s21_matrix_to_double(A, &A_double) != OK) return MEMORY_FAILED;

  if (A_double.rows == 1) {
    *result = A_double.matrix[0][0];
  } else if (A_double.rows == 2) {
    *result = A_double.matrix[0][0] * A_double.matrix[1][1] -
              A_double.matrix[0][1] * A_double.matrix[1][0];
  } else {
    *result = 0.0;
    for (int j = 0; j < A_double.columns; j++) {
      matrix_t minor;
      if (s21_create_matrix(A_double.rows - 1, A_double.columns - 1, &minor) !=
          OK) {
        s21_remove_matrix(&A_double);
        return MEMORY_FAILED;
      }

      for (int i = 1; i < A_double.rows; i++) {
        for (int k = 0, y = 0; k < A_double.columns; k++) {
          if (k != j) {
            minor.matrix[i - 1][y++] = A_double.matrix[i][k];
          }
        }
      }

      double det;
      if (s21_determinant(&minor, &det) != OK) {
        s21_remove_matrix(&minor);
        s21_remove_matrix(&A_double);
        return CALCULATION_ERROR;
      }
      *result += pow(-1, j) * A_double.matrix[0][j] * det;

      s21_remove_matrix(&minor);
    }
  }
  s21_remove_matrix(&A_double);
  return OK;
}

int s21_matrix_to_double(matrix_t *A, matrix_t *result) {
  if (!A || !result) return INCORRECT_MATRIX;

  if (s21_create_matrix(A->rows, A->columns, result) != OK)
    return MEMORY_FAILED;

  for (int i = 0; i < A->rows; i++) {
    for (int j = 0; j < A->columns; j++) {
      result->matrix[i][j] = (double)A->matrix[i][j];
    }
  }
  return OK;
}
