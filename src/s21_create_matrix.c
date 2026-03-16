#include "s21_matrix.h"

int s21_create_matrix(int rows, int columns, matrix_t *result) {
  if (rows <= 0 || columns <= 0 || !result) return INCORRECT_MATRIX;

  result->rows = rows;
  result->columns = columns;

  result->matrix = malloc(rows * sizeof(double *));
  if (!result->matrix) return MEMORY_FAILED;

  for (int i = 0; i < rows; i++) {
    result->matrix[i] = malloc(columns * sizeof(double));
    if (!result->matrix[i]) {
      for (int j = 0; j < i; j++) free(result->matrix[j]);
      free(result->matrix);
      return MEMORY_FAILED;
    }

    for (int j = 0; j < columns; j++) {
      result->matrix[i][j] = 0.0;
    }
  }

  return OK;
}
