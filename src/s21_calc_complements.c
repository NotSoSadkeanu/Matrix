#include "s21_matrix.h"

int s21_calc_complements(matrix_t *A, matrix_t *result) {
  int code = 0;
  if (!A || !A->matrix || A->rows <= 0 || A->columns <= 0) {
    code = INCORRECT_MATRIX;
  } else if (A->rows != A->columns) {
    code = CALCULATION_ERROR;
  } else {
    code = s21_create_matrix(A->rows, A->columns, result);
    if (!code) {
      int size = A->rows;
      matrix_t minor;
      for (int i = 0; i < size; i++) {
        for (int j = 0; j < size; j++) {
          s21_create_matrix(size - 1, size - 1, &minor);

          for (int row = 0, minor_row = 0; row < size; row++) {
            if (row == i) continue;
            for (int col = 0, minor_col = 0; col < size; col++) {
              if (col == j) continue;
              minor.matrix[minor_row][minor_col] = A->matrix[row][col];
              minor_col++;
            }
            minor_row++;
          }

          double minor_det;
          s21_determinant(&minor, &minor_det);
          result->matrix[i][j] = pow(-1, i + j) * minor_det;

          s21_remove_matrix(&minor);
        }
      }
    }
  }
  return code;
}
