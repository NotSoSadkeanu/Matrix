#include "s21_matrix.h"

int s21_inverse_matrix(matrix_t *A, matrix_t *result) {
  if (!A || !A->matrix || A->rows == 0 || A->columns == 0) {
    return INCORRECT_MATRIX;
  }

  double det;
  if (s21_determinant(A, &det) != OK || fabs(det) < 1e-7) {
    return CALCULATION_ERROR;
  }

  if (A->rows == 1) {
    if (s21_create_matrix(1, 1, result) != OK) {
      return MEMORY_FAILED;
    }
    result->matrix[0][0] = 1 / A->matrix[0][0];
  } else {
    matrix_t complements, transposed;

    int status = OK;

    if (s21_calc_complements(A, &complements) != OK) {
      status = MEMORY_FAILED;
    } else if (s21_transpose(&complements, &transposed) != OK) {
      status = MEMORY_FAILED;
    } else {
      status = s21_mult_number(&transposed, 1 / det, result);
    }

    s21_remove_matrix(&complements);
    s21_remove_matrix(&transposed);

    return status;
  }

  return OK;
}
