#include <check.h>

#include "../s21_matrix.h"

#define OK 0
#define ERROR_INIT 1
#define ERROR_CALC 2

void s21_init_matrix(double number, matrix_t *A) {
  for (int x = 0; x < A->rows; x += 1) {
    for (int y = 0; y < A->columns; number += 1.0, y += 1)
      A->matrix[x][y] = number;
  }
}

void set_values(const double *nums, matrix_t *A) {
  int count = 0;
  for (int i = 0; i < A->rows; i++) {
    for (int j = 0; j < A->columns; j++) {
      A->matrix[i][j] = nums[count];
      count++;
    }
  }
}

START_TEST(test_inverse_matrix_code_1) {
  matrix_t A = {0}, R_0 = {0};
  s21_create_matrix(3, 3, &A);
  s21_init_matrix(2, &A);
  s21_remove_matrix(&A);
  ck_assert_int_eq(s21_inverse_matrix(&A, &R_0), 1);

  matrix_t C = {NULL, 2, 2}, R_2 = {0};
  ck_assert_int_eq(s21_inverse_matrix(&A, &R_2), 1);
  s21_remove_matrix(&C);
}
END_TEST

START_TEST(test_inverse_matrix_code_2) {
  matrix_t A = {0}, R_0 = {0};
  s21_create_matrix(3, 3, &A);
  s21_init_matrix(1, &A);
  ck_assert_int_eq(s21_inverse_matrix(&A, &R_0), 2);
  s21_remove_matrix(&A);

  matrix_t B = {0}, R_1 = {0};
  s21_create_matrix(3, 2, &B);
  s21_init_matrix(5, &A);
  ck_assert_int_eq(s21_inverse_matrix(&B, &R_1), 2);
  s21_remove_matrix(&B);
}
END_TEST

START_TEST(test_transpose_code_0) {
  matrix_t A = {0}, R_0, X_0;
  s21_create_matrix(2, 2, &A);
  s21_create_matrix(2, 2, &X_0);

  ck_assert_int_eq(s21_transpose(&A, &R_0), 0);

  X_0.matrix[0][0] = 0.0;
  X_0.matrix[0][1] = 0.0;
  X_0.matrix[1][0] = 0.0;
  X_0.matrix[1][1] = 0.0;

  ck_assert_int_eq(s21_eq_matrix(&R_0, &X_0), 1);

  s21_remove_matrix(&A);
  s21_remove_matrix(&R_0);
  s21_remove_matrix(&X_0);

  matrix_t B = {0}, R_1, X_1;
  s21_create_matrix(2, 3, &B);
  s21_create_matrix(3, 2, &X_1);

  s21_init_matrix(1, &B);

  ck_assert_int_eq(s21_transpose(&B, &R_1), 0);

  X_1.matrix[0][0] = 1.0;
  X_1.matrix[0][1] = 4.0;
  X_1.matrix[1][0] = 2.0;
  X_1.matrix[1][1] = 5.0;
  X_1.matrix[2][0] = 3.0;
  X_1.matrix[2][1] = 6.0;

  ck_assert_int_eq(s21_eq_matrix(&R_1, &X_1), 1);

  s21_remove_matrix(&B);
  s21_remove_matrix(&R_1);
  s21_remove_matrix(&X_1);

  matrix_t C = {0}, R_2, X_2;
  s21_create_matrix(4, 3, &C);
  s21_create_matrix(3, 4, &X_2);

  s21_init_matrix(2, &C);

  ck_assert_int_eq(s21_transpose(&C, &R_2), 0);

  X_2.matrix[0][0] = 2.0;
  X_2.matrix[0][1] = 5.0;
  X_2.matrix[0][2] = 8.0;
  X_2.matrix[0][3] = 11.0;
  X_2.matrix[1][0] = 3.0;
  X_2.matrix[1][1] = 6.0;
  X_2.matrix[1][2] = 9.0;
  X_2.matrix[1][3] = 12.0;
  X_2.matrix[2][0] = 4.0;
  X_2.matrix[2][1] = 7.0;
  X_2.matrix[2][2] = 10.0;
  X_2.matrix[2][3] = 13.0;

  ck_assert_int_eq(s21_eq_matrix(&R_2, &X_2), 1);

  s21_remove_matrix(&C);
  s21_remove_matrix(&R_2);
  s21_remove_matrix(&X_2);
  //
  matrix_t D = {0}, R_3, X_3;
  s21_create_matrix(3, 5, &D);
  s21_create_matrix(5, 3, &X_3);

  s21_init_matrix(2, &D);

  ck_assert_int_eq(s21_transpose(&D, &R_3), 0);

  X_3.matrix[0][0] = 2.0;
  X_3.matrix[0][1] = 7.0;
  X_3.matrix[0][2] = 12.0;
  X_3.matrix[1][0] = 3.0;
  X_3.matrix[1][1] = 8.0;
  X_3.matrix[1][2] = 13.0;
  X_3.matrix[2][0] = 4.0;
  X_3.matrix[2][1] = 9.0;
  X_3.matrix[2][2] = 14.0;
  X_3.matrix[3][0] = 5.0;
  X_3.matrix[3][1] = 10.0;
  X_3.matrix[3][2] = 15.0;
  X_3.matrix[4][0] = 6.0;
  X_3.matrix[4][1] = 11.0;
  X_3.matrix[4][2] = 16.0;

  ck_assert_int_eq(s21_eq_matrix(&R_3, &X_3), 1);

  s21_remove_matrix(&D);
  s21_remove_matrix(&R_3);
  s21_remove_matrix(&X_3);
  //
  matrix_t E = {0}, R_4, X_4;
  s21_create_matrix(3, 3, &E);
  s21_create_matrix(3, 3, &X_4);

  s21_init_matrix(-3, &E);

  ck_assert_int_eq(s21_transpose(&E, &R_4), 0);

  X_4.matrix[0][0] = -3;
  X_4.matrix[0][1] = 0;
  X_4.matrix[0][2] = 3;
  X_4.matrix[1][0] = -2;
  X_4.matrix[1][1] = 1;
  X_4.matrix[1][2] = 4;
  X_4.matrix[2][0] = -1;
  X_4.matrix[2][1] = 2;
  X_4.matrix[2][2] = 5;

  ck_assert_int_eq(s21_eq_matrix(&R_4, &X_4), 1);

  s21_remove_matrix(&E);
  s21_remove_matrix(&R_4);
  s21_remove_matrix(&X_4);
  //
}
END_TEST

START_TEST(test_sum_matrix_code_0) {
  matrix_t A = {0}, A_2 = {0}, R_0, X_0;
  s21_create_matrix(2, 2, &A);
  s21_create_matrix(2, 2, &A_2);
  s21_create_matrix(2, 2, &X_0);

  ck_assert_int_eq(s21_sum_matrix(&A, &A_2, &R_0), 0);

  X_0.matrix[0][0] = 0.0;
  X_0.matrix[0][1] = 0.0;
  X_0.matrix[1][0] = 0.0;
  X_0.matrix[1][1] = 0.0;

  ck_assert_int_eq(s21_eq_matrix(&R_0, &X_0), 1);

  s21_remove_matrix(&A);
  s21_remove_matrix(&A_2);
  s21_remove_matrix(&R_0);
  s21_remove_matrix(&X_0);

  matrix_t B = {0}, B_2 = {0}, R_1, X_1;
  s21_create_matrix(2, 3, &B);
  s21_create_matrix(2, 3, &B_2);
  s21_create_matrix(2, 3, &X_1);

  s21_init_matrix(1, &B);
  s21_init_matrix(1, &B_2);

  ck_assert_int_eq(s21_sum_matrix(&B, &B_2, &R_1), 0);

  X_1.matrix[0][0] = 2.0;
  X_1.matrix[0][1] = 4.0;
  X_1.matrix[0][2] = 6.0;
  X_1.matrix[1][0] = 8.0;
  X_1.matrix[1][1] = 10.0;
  X_1.matrix[1][2] = 12.0;

  ck_assert_int_eq(s21_eq_matrix(&R_1, &X_1), 1);

  s21_remove_matrix(&B);
  s21_remove_matrix(&B_2);
  s21_remove_matrix(&R_1);
  s21_remove_matrix(&X_1);
  //
  matrix_t C = {0}, C_2 = {0}, R_2, X_2;
  s21_create_matrix(4, 3, &C);
  s21_create_matrix(4, 3, &C_2);
  s21_create_matrix(4, 3, &X_2);

  s21_init_matrix(1, &C);
  s21_init_matrix(1, &C_2);

  ck_assert_int_eq(s21_sum_matrix(&C, &C_2, &R_2), 0);

  X_2.matrix[0][0] = 2.0;
  X_2.matrix[0][1] = 4.0;
  X_2.matrix[0][2] = 6.0;
  X_2.matrix[1][0] = 8.0;
  X_2.matrix[1][1] = 10.0;
  X_2.matrix[1][2] = 12.0;
  X_2.matrix[2][0] = 14.0;
  X_2.matrix[2][1] = 16.0;
  X_2.matrix[2][2] = 18.0;
  X_2.matrix[3][0] = 20.0;
  X_2.matrix[3][1] = 22.0;
  X_2.matrix[3][2] = 24.0;

  ck_assert_int_eq(s21_eq_matrix(&R_2, &X_2), 1);

  s21_remove_matrix(&C);
  s21_remove_matrix(&C_2);
  s21_remove_matrix(&R_2);
  s21_remove_matrix(&X_2);
  //
  matrix_t D = {0}, D_2 = {0}, R_3, X_3;
  s21_create_matrix(5, 3, &D);
  s21_create_matrix(5, 3, &D_2);
  s21_create_matrix(5, 3, &X_3);

  s21_init_matrix(1, &D);
  s21_init_matrix(1, &D_2);

  ck_assert_int_eq(s21_sum_matrix(&D, &D_2, &R_3), 0);

  X_3.matrix[0][0] = 2.0;
  X_3.matrix[0][1] = 4.0;
  X_3.matrix[0][2] = 6.0;
  X_3.matrix[1][0] = 8.0;
  X_3.matrix[1][1] = 10.0;
  X_3.matrix[1][2] = 12.0;
  X_3.matrix[2][0] = 14.0;
  X_3.matrix[2][1] = 16.0;
  X_3.matrix[2][2] = 18.0;
  X_3.matrix[3][0] = 20.0;
  X_3.matrix[3][1] = 22.0;
  X_3.matrix[3][2] = 24.0;
  X_3.matrix[4][0] = 26.0;
  X_3.matrix[4][1] = 28.0;
  X_3.matrix[4][2] = 30.0;

  ck_assert_int_eq(s21_eq_matrix(&R_3, &X_3), 1);

  s21_remove_matrix(&D);
  s21_remove_matrix(&D_2);
  s21_remove_matrix(&R_3);
  s21_remove_matrix(&X_3);
  //
  matrix_t E = {0}, E_2 = {0}, R_4, X_4;
  s21_create_matrix(5, 5, &E);
  s21_create_matrix(5, 5, &E_2);
  s21_create_matrix(5, 5, &X_4);

  s21_init_matrix(3, &E);
  s21_init_matrix(3, &E_2);

  ck_assert_int_eq(s21_sum_matrix(&E, &E_2, &R_4), 0);

  X_4.matrix[0][0] = 6.0;
  X_4.matrix[0][1] = 8.0;
  X_4.matrix[0][2] = 10.0;
  X_4.matrix[0][3] = 12.0;
  X_4.matrix[0][4] = 14.0;
  X_4.matrix[1][0] = 16.0;
  X_4.matrix[1][1] = 18.0;
  X_4.matrix[1][2] = 20.0;
  X_4.matrix[1][3] = 22.0;
  X_4.matrix[1][4] = 24.0;
  X_4.matrix[2][0] = 26.0;
  X_4.matrix[2][1] = 28.0;
  X_4.matrix[2][2] = 30.0;
  X_4.matrix[2][3] = 32.0;
  X_4.matrix[2][4] = 34.0;
  X_4.matrix[3][0] = 36.0;
  X_4.matrix[3][1] = 38.0;
  X_4.matrix[3][2] = 40.0;
  X_4.matrix[3][3] = 42.0;
  X_4.matrix[3][4] = 44.0;
  X_4.matrix[4][0] = 46.0;
  X_4.matrix[4][1] = 48.0;
  X_4.matrix[4][2] = 50.0;
  X_4.matrix[4][3] = 52.0;
  X_4.matrix[4][4] = 54.0;

  ck_assert_int_eq(s21_eq_matrix(&R_4, &X_4), 1);

  s21_remove_matrix(&E);
  s21_remove_matrix(&E_2);
  s21_remove_matrix(&R_4);
  s21_remove_matrix(&X_4);
  //
  matrix_t F = {0}, F_2 = {0}, R_5, X_5;
  s21_create_matrix(5, 2, &F);
  s21_create_matrix(5, 2, &F_2);
  s21_create_matrix(5, 2, &X_5);

  s21_init_matrix(3, &F);
  s21_init_matrix(3, &F_2);

  ck_assert_int_eq(s21_sum_matrix(&F, &F_2, &R_5), 0);

  X_5.matrix[0][0] = 6.0;
  X_5.matrix[0][1] = 8.0;
  X_5.matrix[1][0] = 10.0;
  X_5.matrix[1][1] = 12.0;
  X_5.matrix[2][0] = 14.0;
  X_5.matrix[2][1] = 16.0;
  X_5.matrix[3][0] = 18.0;
  X_5.matrix[3][1] = 20.0;
  X_5.matrix[4][0] = 22.0;
  X_5.matrix[4][1] = 24.0;

  ck_assert_int_eq(s21_eq_matrix(&R_5, &X_5), 1);

  s21_remove_matrix(&F);
  s21_remove_matrix(&F_2);
  s21_remove_matrix(&R_5);
  s21_remove_matrix(&X_5);
}
END_TEST

START_TEST(test_sum_matrix_code_2) {
  matrix_t A = {0}, A_2 = {0}, R_0;
  s21_create_matrix(2, 3, &A);
  s21_create_matrix(2, 2, &A_2);

  ck_assert_int_eq(s21_sum_matrix(&A, &A_2, &R_0), 2);

  s21_remove_matrix(&A);
  s21_remove_matrix(&A_2);

  matrix_t B = {0}, B_2 = {0}, R_1;
  s21_create_matrix(2, 3, &B);
  s21_create_matrix(2, 4, &B_2);

  s21_init_matrix(0, &B);
  s21_init_matrix(1, &B_2);

  ck_assert_int_eq(s21_sum_matrix(&B, &B_2, &R_1), 2);

  s21_remove_matrix(&B);
  s21_remove_matrix(&B_2);

  //
  matrix_t C = {0}, C_2 = {0}, R_2;
  s21_create_matrix(4, 3, &C);
  s21_create_matrix(4, 2, &C_2);

  s21_init_matrix(1, &C);
  s21_init_matrix(1, &C_2);

  ck_assert_int_eq(s21_sum_matrix(&C, &C_2, &R_2), 2);

  s21_remove_matrix(&C);
  s21_remove_matrix(&C_2);

  //
  matrix_t D = {0}, D_2 = {0}, R_3;
  s21_create_matrix(4, 5, &D);
  s21_create_matrix(4, 3, &D_2);

  s21_init_matrix(2, &D);
  s21_init_matrix(4, &D_2);

  ck_assert_int_eq(s21_sum_matrix(&D, &D_2, &R_3), 2);

  s21_remove_matrix(&D);
  s21_remove_matrix(&D_2);

  //
  matrix_t E = {0}, E_2 = {0}, R_4;
  s21_create_matrix(5, 5, &E);
  s21_create_matrix(5, 6, &E_2);

  s21_init_matrix(3, &E);
  s21_init_matrix(3, &E_2);

  ck_assert_int_eq(s21_sum_matrix(&E, &E_2, &R_4), 2);

  s21_remove_matrix(&E);
  s21_remove_matrix(&E_2);

  //
  matrix_t F = {0}, F_2 = {0}, R_5;
  s21_create_matrix(5, 2, &F);
  s21_create_matrix(2, 3, &F_2);

  s21_init_matrix(3, &F);
  s21_init_matrix(1, &F_2);

  ck_assert_int_eq(s21_sum_matrix(&F, &F_2, &R_5), 2);

  s21_remove_matrix(&F);
  s21_remove_matrix(&F_2);
}
END_TEST

START_TEST(complements_1) {
  int answer = s21_calc_complements(NULL, NULL);
  ck_assert_int_eq(answer, 1);
}
END_TEST

// START_TEST(complements_2) {
//   matrix_t A;
//   matrix_t B;
//   s21_create_matrix(10, 10, &A);
//   A.rows = 0;
//   int answer = s21_calc_complements(&A, &B);
//   ck_assert_int_eq(answer, 1);
//   s21_remove_matrix(&A);
// }
// END_TEST

START_TEST(complements_3) {
  matrix_t A;
  matrix_t B;
  s21_create_matrix(10, 9, &A);
  int answer = s21_calc_complements(&A, &B);
  ck_assert_int_eq(answer, 2);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(sub_1) {
  matrix_t A;
  matrix_t B;
  matrix_t C;
  matrix_t D;
  s21_create_matrix(1, 1, &A);
  s21_create_matrix(1, 1, &B);
  s21_create_matrix(1, 1, &C);
  A.matrix[0][0] = 38.12389;
  B.matrix[0][0] = -129.4910;
  C.matrix[0][0] = 167.61489;
  int res = s21_sub_matrix(&A, &B, &D);
  ck_assert_int_eq(s21_eq_matrix(&C, &D), 1);
  ck_assert_int_eq(res, 0);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&C);
  s21_remove_matrix(&D);
}
END_TEST

START_TEST(sub_5) {
  matrix_t A;
  matrix_t B;
  matrix_t C;
  s21_create_matrix(2, 2, &A);
  s21_create_matrix(2, 1, &B);
  int res = s21_sub_matrix(&A, &B, &C);
  ck_assert_int_eq(res, 2);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
}
END_TEST

// START_TEST(sub_6) {
//   matrix_t A;
//   matrix_t B;
//   matrix_t C;
//   s21_create_matrix(10, 10, &A);
//   s21_create_matrix(10, 10, &B);
//   A.rows = 0;
//   int res = s21_sub_matrix(&A, &B, &C);
//   ck_assert_int_eq(res, 1);
//   s21_remove_matrix(&A);
//   s21_remove_matrix(&B);
// }
// END_TEST

START_TEST(test_eq_matrix_code_1) {
  matrix_t A = {0}, A_2 = {0};
  s21_create_matrix(2, 2, &A);
  s21_create_matrix(2, 2, &A_2);

  ck_assert_int_eq(s21_eq_matrix(&A, &A_2), 1);

  s21_remove_matrix(&A);
  s21_remove_matrix(&A_2);

  matrix_t B = {0}, B_2 = {0};
  s21_create_matrix(2, 3, &B);
  s21_create_matrix(2, 3, &B_2);

  s21_init_matrix(1, &B);
  s21_init_matrix(1, &B_2);

  ck_assert_int_eq(s21_eq_matrix(&B, &B_2), 1);

  s21_remove_matrix(&B);
  s21_remove_matrix(&B_2);
  //
  matrix_t C = {0}, C_2 = {0};
  s21_create_matrix(4, 3, &C);
  s21_create_matrix(4, 3, &C_2);

  s21_init_matrix(2, &C);
  s21_init_matrix(2, &C_2);

  ck_assert_int_eq(s21_eq_matrix(&C, &C_2), 1);

  s21_remove_matrix(&C);
  s21_remove_matrix(&C_2);
  //
  matrix_t D = {0}, D_2 = {0};
  s21_create_matrix(4, 3, &D);
  s21_create_matrix(4, 3, &D_2);

  s21_init_matrix(2, &D);
  s21_init_matrix(2, &D_2);

  ck_assert_int_eq(s21_eq_matrix(&D, &D_2), 1);

  s21_remove_matrix(&D);
  s21_remove_matrix(&D_2);
  //
  matrix_t E = {0}, E_2 = {0};
  s21_create_matrix(5, 5, &E);
  s21_create_matrix(5, 5, &E_2);

  s21_init_matrix(3, &E);
  s21_init_matrix(3, &E_2);

  ck_assert_int_eq(s21_eq_matrix(&E, &E_2), 1);

  s21_remove_matrix(&E);
  s21_remove_matrix(&E_2);
  //
  matrix_t F = {0}, F_2 = {0};
  s21_create_matrix(5, 2, &F);
  s21_create_matrix(5, 2, &F_2);

  s21_init_matrix(3, &F);
  s21_init_matrix(3, &F_2);

  ck_assert_int_eq(s21_eq_matrix(&F, &F_2), 1);

  s21_remove_matrix(&F);
  s21_remove_matrix(&F_2);
}
END_TEST

START_TEST(test_eq_matrix_code_0) {
  matrix_t A = {0}, A_2 = {0};
  s21_create_matrix(4, 3, &A);
  s21_create_matrix(2, 2, &A_2);

  ck_assert_int_eq(s21_eq_matrix(&A, &A_2), 0);

  s21_remove_matrix(&A);
  s21_remove_matrix(&A_2);

  matrix_t B = {0}, B_2 = {0};
  s21_create_matrix(2, 3, &B);
  s21_create_matrix(2, 3, &B_2);

  s21_init_matrix(0, &B);
  s21_init_matrix(1, &B_2);

  ck_assert_int_eq(s21_eq_matrix(&B, &B_2), 0);

  s21_remove_matrix(&B);
  s21_remove_matrix(&B_2);
  //
  matrix_t C = {0}, C_2 = {0};
  s21_create_matrix(2, 3, &C);
  s21_create_matrix(4, 2, &C_2);

  s21_init_matrix(2, &C);
  s21_init_matrix(1, &C_2);

  ck_assert_int_eq(s21_eq_matrix(&C, &C_2), 0);

  s21_remove_matrix(&C);
  s21_remove_matrix(&C_2);
  //
  matrix_t D = {0}, D_2 = {0};
  s21_create_matrix(4, 5, &D);
  s21_create_matrix(4, 5, &D_2);

  s21_init_matrix(2, &D);
  s21_init_matrix(4, &D_2);

  ck_assert_int_eq(s21_eq_matrix(&D, &D_2), 0);

  s21_remove_matrix(&D);
  s21_remove_matrix(&D_2);
  //
  matrix_t E = {0}, E_2 = {0};
  s21_create_matrix(5, 5, &E);
  s21_create_matrix(5, 6, &E_2);

  s21_init_matrix(3, &E);
  s21_init_matrix(3, &E_2);

  ck_assert_int_eq(s21_eq_matrix(&E, &E_2), 0);

  s21_remove_matrix(&E);
  s21_remove_matrix(&E_2);
  //
  matrix_t F = {0}, F_2 = {0};
  s21_create_matrix(5, 2, &F);
  s21_create_matrix(2, 2, &F_2);

  s21_init_matrix(3, &F);
  s21_init_matrix(1, &F_2);

  ck_assert_int_eq(s21_eq_matrix(&F, &F_2), 0);

  s21_remove_matrix(&F);
  s21_remove_matrix(&F_2);
}
END_TEST

START_TEST(test_sub_matrix_code_0) {
  matrix_t A = {0}, A_2 = {0}, R_0, X_0;
  s21_create_matrix(2, 2, &A);
  s21_create_matrix(2, 2, &A_2);
  s21_create_matrix(2, 2, &X_0);

  ck_assert_int_eq(s21_sub_matrix(&A, &A_2, &R_0), 0);

  X_0.matrix[0][0] = 0.0;
  X_0.matrix[0][1] = 0.0;
  X_0.matrix[1][0] = 0.0;
  X_0.matrix[1][1] = 0.0;

  ck_assert_int_eq(s21_eq_matrix(&R_0, &X_0), 1);

  s21_remove_matrix(&A);
  s21_remove_matrix(&A_2);
  s21_remove_matrix(&R_0);
  s21_remove_matrix(&X_0);

  matrix_t B = {0}, B_2 = {0}, R_1, X_1;
  s21_create_matrix(2, 3, &B);
  s21_create_matrix(2, 3, &B_2);
  s21_create_matrix(2, 3, &X_1);

  s21_init_matrix(1, &B);
  s21_init_matrix(1, &B_2);

  ck_assert_int_eq(s21_sub_matrix(&B, &B_2, &R_1), 0);

  X_1.matrix[0][0] = 0.0;
  X_1.matrix[0][1] = 0.0;
  X_1.matrix[0][2] = 0.0;
  X_1.matrix[1][0] = 0.0;
  X_1.matrix[1][1] = 0.0;
  X_1.matrix[1][2] = 0.0;

  ck_assert_int_eq(s21_eq_matrix(&R_1, &X_1), 1);

  s21_remove_matrix(&B);
  s21_remove_matrix(&B_2);
  s21_remove_matrix(&R_1);
  s21_remove_matrix(&X_1);
  //
  matrix_t C = {0}, C_2 = {0}, R_2, X_2;
  s21_create_matrix(4, 3, &C);
  s21_create_matrix(4, 3, &C_2);
  s21_create_matrix(4, 3, &X_2);

  s21_init_matrix(2, &C);
  s21_init_matrix(1, &C_2);

  ck_assert_int_eq(s21_sub_matrix(&C, &C_2, &R_2), 0);

  X_2.matrix[0][0] = 1.0;
  X_2.matrix[0][1] = 1.0;
  X_2.matrix[0][2] = 1.0;
  X_2.matrix[1][0] = 1.0;
  X_2.matrix[1][1] = 1.0;
  X_2.matrix[1][2] = 1.0;
  X_2.matrix[2][0] = 1.0;
  X_2.matrix[2][1] = 1.0;
  X_2.matrix[2][2] = 1.0;
  X_2.matrix[3][0] = 1.0;
  X_2.matrix[3][1] = 1.0;
  X_2.matrix[3][2] = 1.0;

  ck_assert_int_eq(s21_eq_matrix(&R_2, &X_2), 1);

  s21_remove_matrix(&C);
  s21_remove_matrix(&C_2);
  s21_remove_matrix(&R_2);
  s21_remove_matrix(&X_2);
  //
  matrix_t D = {0}, D_2 = {0}, R_3, X_3;
  s21_create_matrix(5, 3, &D);
  s21_create_matrix(5, 3, &D_2);
  s21_create_matrix(5, 3, &X_3);

  s21_init_matrix(2, &D_2);

  ck_assert_int_eq(s21_sub_matrix(&D, &D_2, &R_3), 0);

  X_3.matrix[0][0] = -2.0;
  X_3.matrix[0][1] = -3.0;
  X_3.matrix[0][2] = -4.0;
  X_3.matrix[1][0] = -5.0;
  X_3.matrix[1][1] = -6.0;
  X_3.matrix[1][2] = -7.0;
  X_3.matrix[2][0] = -8.0;
  X_3.matrix[2][1] = -9.0;
  X_3.matrix[2][2] = -10.0;
  X_3.matrix[3][0] = -11.0;
  X_3.matrix[3][1] = -12.0;
  X_3.matrix[3][2] = -13.0;
  X_3.matrix[4][0] = -14.0;
  X_3.matrix[4][1] = -15.0;
  X_3.matrix[4][2] = -16.0;

  ck_assert_int_eq(s21_eq_matrix(&R_3, &X_3), 1);

  s21_remove_matrix(&D);
  s21_remove_matrix(&D_2);
  s21_remove_matrix(&R_3);
  s21_remove_matrix(&X_3);
  //
  matrix_t E = {0}, E_2 = {0}, R_4, X_4;
  s21_create_matrix(5, 5, &E);
  s21_create_matrix(5, 5, &E_2);
  s21_create_matrix(5, 5, &X_4);

  s21_init_matrix(-3, &E);
  s21_init_matrix(-5, &E_2);

  ck_assert_int_eq(s21_sub_matrix(&E, &E_2, &R_4), 0);

  X_4.matrix[0][0] = 2;
  X_4.matrix[0][1] = 2;
  X_4.matrix[0][2] = 2;
  X_4.matrix[0][3] = 2;
  X_4.matrix[0][4] = 2;
  X_4.matrix[1][0] = 2;
  X_4.matrix[1][1] = 2;
  X_4.matrix[1][2] = 2;
  X_4.matrix[1][3] = 2;
  X_4.matrix[1][4] = 2;
  X_4.matrix[2][0] = 2;
  X_4.matrix[2][1] = 2;
  X_4.matrix[2][2] = 2;
  X_4.matrix[2][3] = 2;
  X_4.matrix[2][4] = 2;
  X_4.matrix[3][0] = 2;
  X_4.matrix[3][1] = 2;
  X_4.matrix[3][2] = 2;
  X_4.matrix[3][3] = 2;
  X_4.matrix[3][4] = 2;
  X_4.matrix[4][0] = 2;
  X_4.matrix[4][1] = 2;
  X_4.matrix[4][2] = 2;
  X_4.matrix[4][3] = 2;
  X_4.matrix[4][4] = 2;

  ck_assert_int_eq(s21_eq_matrix(&R_4, &X_4), 1);

  s21_remove_matrix(&E);
  s21_remove_matrix(&E_2);
  s21_remove_matrix(&R_4);
  s21_remove_matrix(&X_4);
  //
  matrix_t F = {0}, F_2 = {0}, R_5, X_5;
  s21_create_matrix(5, 2, &F);
  s21_create_matrix(5, 2, &F_2);
  s21_create_matrix(5, 2, &X_5);

  s21_init_matrix(4, &F);
  s21_init_matrix(-2, &F_2);

  ck_assert_int_eq(s21_sub_matrix(&F, &F_2, &R_5), 0);

  X_5.matrix[0][0] = 6.0;
  X_5.matrix[0][1] = 6.0;
  X_5.matrix[1][0] = 6.0;
  X_5.matrix[1][1] = 6.0;
  X_5.matrix[2][0] = 6.0;
  X_5.matrix[2][1] = 6.0;
  X_5.matrix[3][0] = 6.0;
  X_5.matrix[3][1] = 6.0;
  X_5.matrix[4][0] = 6.0;
  X_5.matrix[4][1] = 6.0;

  ck_assert_int_eq(s21_eq_matrix(&R_5, &X_5), 1);

  s21_remove_matrix(&F);
  s21_remove_matrix(&F_2);
  s21_remove_matrix(&R_5);
  s21_remove_matrix(&X_5);
}
END_TEST

// START_TEST(test_sub_matrix_code_1) {
//   matrix_t A_2 = {0}, R_0 = {0};
//   matrix_t *A = NULL;
//   s21_create_matrix(-2, -3, &A_2);

//   ck_assert_int_eq(s21_sub_matrix(A, &A_2, &R_0), 1);

//   //
//   matrix_t B, B_2 = {0}, R_1 = {0};
//   s21_create_matrix(2, 3, &B);
//   B.matrix = NULL;

//   s21_create_matrix(2, 2, &B_2);

//   s21_init_matrix(1, &B_2);

//   ck_assert_int_eq(s21_sub_matrix(&B, &B_2, &R_1), 1);

//   s21_remove_matrix(&B);
//   s21_remove_matrix(&B_2);
//   // s21_remove_matrix(&R_1);

//   matrix_t C = {0}, C_2 = {0}, R_2 = {0};
//   s21_create_matrix(2, 3, &C);
//   s21_create_matrix(2, 4, &C_2);

//   C.matrix = NULL;

//   s21_init_matrix(1, &C_2);

//   ck_assert_int_eq(s21_sub_matrix(&C, &C_2, &R_2), 1);

//   s21_remove_matrix(&C);
//   s21_remove_matrix(&C_2);
//   // s21_remove_matrix(&R_2);
// }
// END_TEST

START_TEST(test_sub_matrix_code_2) {
  matrix_t A = {0}, A_2 = {0}, R_0;
  s21_create_matrix(2, 3, &A);
  s21_create_matrix(2, 2, &A_2);

  ck_assert_int_eq(s21_sub_matrix(&A, &A_2, &R_0), 2);

  s21_remove_matrix(&A);
  s21_remove_matrix(&A_2);

  matrix_t B = {0}, B_2 = {0}, R_1;
  s21_create_matrix(2, 3, &B);
  s21_create_matrix(2, 4, &B_2);

  s21_init_matrix(0, &B);
  s21_init_matrix(1, &B_2);

  ck_assert_int_eq(s21_sub_matrix(&B, &B_2, &R_1), 2);

  s21_remove_matrix(&B);
  s21_remove_matrix(&B_2);

  //
  matrix_t C = {0}, C_2 = {0}, R_2;
  s21_create_matrix(4, 3, &C);
  s21_create_matrix(4, 2, &C_2);

  s21_init_matrix(1, &C);
  s21_init_matrix(1, &C_2);

  ck_assert_int_eq(s21_sub_matrix(&C, &C_2, &R_2), 2);

  s21_remove_matrix(&C);
  s21_remove_matrix(&C_2);

  //
  matrix_t E = {0}, E_2 = {0}, R_4;
  s21_create_matrix(5, 5, &E);
  s21_create_matrix(5, 6, &E_2);

  s21_init_matrix(3, &E);
  s21_init_matrix(3, &E_2);

  ck_assert_int_eq(s21_sub_matrix(&E, &E_2, &R_4), 2);

  s21_remove_matrix(&E);
  s21_remove_matrix(&E_2);

  //
  matrix_t F = {0}, F_2 = {0}, R_5;
  s21_create_matrix(5, 2, &F);
  s21_create_matrix(2, 3, &F_2);

  s21_init_matrix(3, &F);
  s21_init_matrix(1, &F_2);

  ck_assert_int_eq(s21_sub_matrix(&F, &F_2, &R_5), 2);

  s21_remove_matrix(&F);
  s21_remove_matrix(&F_2);
}
END_TEST

START_TEST(s21_create_matrix_01) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(1, 1, &A);
  ck_assert_int_eq(res, OK);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_create_matrix_02) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(2, 2, &A);
  ck_assert_int_eq(res, OK);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_create_matrix_03) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(3, 2, &A);
  ck_assert_int_eq(res, OK);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_create_matrix_04) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(2, 4, &A);
  ck_assert_int_eq(res, OK);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_create_matrix_05) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(10, 15, &A);
  ck_assert_int_eq(res, OK);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_create_matrix_06) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(0, 0, &A);
  ck_assert_int_eq(res, ERROR_INIT);
}
END_TEST

START_TEST(s21_create_matrix_07) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(1, 0, &A);
  ck_assert_int_eq(res, ERROR_INIT);
}
END_TEST

START_TEST(s21_create_matrix_08) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(0, 1, &A);
  ck_assert_int_eq(res, ERROR_INIT);
}
END_TEST

START_TEST(s21_create_matrix_09) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(-1, 1, &A);
  ck_assert_int_eq(res, ERROR_INIT);
}
END_TEST

START_TEST(s21_create_matrix_10) {
  int res = 0;

  res = s21_create_matrix(2, 2, NULL);
  ck_assert_int_eq(res, ERROR_INIT);
}
END_TEST

START_TEST(s21_remove_matrix_01) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(2, 2, &A);
  s21_remove_matrix(&A);
  if (A.matrix != NULL) {
    res = ERROR_INIT;
  }
  ck_assert_int_eq(res, OK);
}
END_TEST

START_TEST(s21_remove_matrix_02) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(1, 1, &A);
  s21_remove_matrix(&A);
  if (A.matrix != NULL) {
    res = ERROR_INIT;
  }
  ck_assert_int_eq(res, OK);
}
END_TEST

START_TEST(s21_remove_matrix_03) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(3, 2, &A);
  s21_remove_matrix(&A);
  if (A.matrix != NULL) {
    res = ERROR_INIT;
  }
  ck_assert_int_eq(res, OK);
}
END_TEST

START_TEST(s21_remove_matrix_04) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(3, 4, &A);
  s21_remove_matrix(&A);
  if (A.matrix != NULL) {
    res = ERROR_INIT;
  }
  ck_assert_int_eq(res, OK);
}
END_TEST

START_TEST(s21_remove_matrix_05) {
  int res = 0;
  matrix_t A = {0};

  res = s21_create_matrix(3, 2, &A);
  s21_remove_matrix(&A);
  if (A.matrix != NULL) {
    res = ERROR_INIT;
  }
  ck_assert_int_eq(res, OK);
}
END_TEST

START_TEST(s21_eq_matrix_01) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};

  s21_create_matrix(3, 2, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(3, 2, &B);
  s21_init_matrix(1.0, &B);

  res = s21_eq_matrix(&A, &B);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_eq_matrix_02) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};

  s21_create_matrix(3, 2, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(3, 2, &B);
  s21_init_matrix(2.0, &B);

  res = s21_eq_matrix(&B, &A);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);

  ck_assert_int_eq(res, FAILURE);
}
END_TEST

START_TEST(s21_eq_matrix_03) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};

  s21_create_matrix(3, 4, &A);
  s21_init_matrix(-5.0, &A);

  s21_create_matrix(3, 4, &B);
  s21_init_matrix(1.0, &B);

  res = s21_eq_matrix(&A, &B);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);

  ck_assert_int_eq(res, FAILURE);
}
END_TEST

START_TEST(s21_eq_matrix_04) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};

  s21_create_matrix(3, 2, &A);
  s21_init_matrix(10.0, &A);

  s21_create_matrix(3, 2, &B);
  s21_init_matrix(-10.0, &B);

  res = s21_eq_matrix(&A, &B);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);

  ck_assert_int_eq(res, FAILURE);
}
END_TEST

START_TEST(s21_eq_matrix_05) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};

  s21_create_matrix(3, 2, &A);
  s21_init_matrix(1.0, &A);
  s21_create_matrix(3, 3, &B);
  s21_init_matrix(1.0, &B);
  res = s21_eq_matrix(&A, &B);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  ck_assert_int_eq(res, FAILURE);
}
END_TEST

START_TEST(s21_eq_matrix_06) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};

  s21_create_matrix(10, 10, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(10, 10, &B);
  s21_init_matrix(1.0, &B);

  res = s21_eq_matrix(&A, &B);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sum_matrix_01) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(1.0, &B);

  s21_sum_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 2.0;
  X.matrix[0][1] = 4.0;
  X.matrix[0][2] = 6.0;
  X.matrix[0][3] = 8.0;
  X.matrix[1][0] = 10.0;
  X.matrix[1][1] = 12.0;
  X.matrix[1][2] = 14.0;
  X.matrix[1][3] = 16.0;
  X.matrix[2][0] = 18.0;
  X.matrix[2][1] = 20.0;
  X.matrix[2][2] = 22.0;
  X.matrix[2][3] = 24.0;
  X.matrix[3][0] = 26.0;
  X.matrix[3][1] = 28.0;
  X.matrix[3][2] = 30.0;
  X.matrix[3][3] = 32.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sum_matrix_02) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(0.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(2.0, &B);

  s21_sum_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 2.0;
  X.matrix[0][1] = 4.0;
  X.matrix[0][2] = 6.0;
  X.matrix[0][3] = 8.0;
  X.matrix[1][0] = 10.0;
  X.matrix[1][1] = 12.0;
  X.matrix[1][2] = 14.0;
  X.matrix[1][3] = 16.0;
  X.matrix[2][0] = 18.0;
  X.matrix[2][1] = 20.0;
  X.matrix[2][2] = 22.0;
  X.matrix[2][3] = 24.0;
  X.matrix[3][0] = 26.0;
  X.matrix[3][1] = 28.0;
  X.matrix[3][2] = 30.0;
  X.matrix[3][3] = 32.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sum_matrix_03) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(-3.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(5.0, &B);

  s21_sum_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 2.0;
  X.matrix[0][1] = 4.0;
  X.matrix[0][2] = 6.0;
  X.matrix[0][3] = 8.0;
  X.matrix[1][0] = 10.0;
  X.matrix[1][1] = 12.0;
  X.matrix[1][2] = 14.0;
  X.matrix[1][3] = 16.0;
  X.matrix[2][0] = 18.0;
  X.matrix[2][1] = 20.0;
  X.matrix[2][2] = 22.0;
  X.matrix[2][3] = 24.0;
  X.matrix[3][0] = 26.0;
  X.matrix[3][1] = 28.0;
  X.matrix[3][2] = 30.0;
  X.matrix[3][3] = 32.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sum_matrix_04) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(5.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(-3.0, &B);

  s21_sum_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 2.0;
  X.matrix[0][1] = 4.0;
  X.matrix[0][2] = 6.0;
  X.matrix[0][3] = 8.0;
  X.matrix[1][0] = 10.0;
  X.matrix[1][1] = 12.0;
  X.matrix[1][2] = 14.0;
  X.matrix[1][3] = 16.0;
  X.matrix[2][0] = 18.0;
  X.matrix[2][1] = 20.0;
  X.matrix[2][2] = 22.0;
  X.matrix[2][3] = 24.0;
  X.matrix[3][0] = 26.0;
  X.matrix[3][1] = 28.0;
  X.matrix[3][2] = 30.0;
  X.matrix[3][3] = 32.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sum_matrix_05) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(4, 2, &B);
  s21_init_matrix(1.0, &B);

  s21_sum_matrix(&A, &B, &Z);

  s21_create_matrix(4, 2, &X);

  X.matrix[0][0] = 2.0;
  X.matrix[0][1] = 4.0;
  X.matrix[1][0] = 6.0;
  X.matrix[1][1] = 8.0;
  X.matrix[2][0] = 10.0;
  X.matrix[2][1] = 12.0;
  X.matrix[3][0] = 14.0;
  X.matrix[3][1] = 16.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sum_matrix_06) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(-1.0, &A);

  s21_create_matrix(4, 2, &B);
  s21_init_matrix(3.0, &B);

  s21_sum_matrix(&A, &B, &Z);

  s21_create_matrix(4, 2, &X);

  X.matrix[0][0] = 2.0;
  X.matrix[0][1] = 4.0;
  X.matrix[1][0] = 6.0;
  X.matrix[1][1] = 8.0;
  X.matrix[2][0] = 10.0;
  X.matrix[2][1] = 12.0;
  X.matrix[3][0] = 14.0;
  X.matrix[3][1] = 16.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sum_matrix_07) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(4.0, &A);

  s21_create_matrix(4, 2, &B);
  s21_init_matrix(-2.0, &B);

  s21_sum_matrix(&A, &B, &Z);

  s21_create_matrix(4, 2, &X);

  X.matrix[0][0] = 2.0;
  X.matrix[0][1] = 4.0;
  X.matrix[1][0] = 6.0;
  X.matrix[1][1] = 8.0;
  X.matrix[2][0] = 10.0;
  X.matrix[2][1] = 12.0;
  X.matrix[3][0] = 14.0;
  X.matrix[3][1] = 16.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sum_matrix_08) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};

  s21_create_matrix(4, 2, &A);

  s21_create_matrix(4, 3, &B);

  res = s21_sum_matrix(&A, &B, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, ERROR_CALC);
}
END_TEST

START_TEST(s21_sub_matrix_01) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(1.0, &B);

  s21_sub_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 0.0;
  X.matrix[0][1] = 0.0;
  X.matrix[0][2] = 0.0;
  X.matrix[0][3] = 0.0;
  X.matrix[1][0] = 0.0;
  X.matrix[1][1] = 0.0;
  X.matrix[1][2] = 0.0;
  X.matrix[1][3] = 0.0;
  X.matrix[2][0] = 0.0;
  X.matrix[2][1] = 0.0;
  X.matrix[2][2] = 0.0;
  X.matrix[2][3] = 0.0;
  X.matrix[3][0] = 0.0;
  X.matrix[3][1] = 0.0;
  X.matrix[3][2] = 0.0;
  X.matrix[3][3] = 0.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sub_matrix_02) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(0.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(2.0, &B);

  s21_sub_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = -2.0;
  X.matrix[0][1] = -2.0;
  X.matrix[0][2] = -2.0;
  X.matrix[0][3] = -2.0;
  X.matrix[1][0] = -2.0;
  X.matrix[1][1] = -2.0;
  X.matrix[1][2] = -2.0;
  X.matrix[1][3] = -2.0;
  X.matrix[2][0] = -2.0;
  X.matrix[2][1] = -2.0;
  X.matrix[2][2] = -2.0;
  X.matrix[2][3] = -2.0;
  X.matrix[3][0] = -2.0;
  X.matrix[3][1] = -2.0;
  X.matrix[3][2] = -2.0;
  X.matrix[3][3] = -2.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sub_matrix_03) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(-3.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(5.0, &B);

  s21_sub_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = -8.0;
  X.matrix[0][1] = -8.0;
  X.matrix[0][2] = -8.0;
  X.matrix[0][3] = -8.0;
  X.matrix[1][0] = -8.0;
  X.matrix[1][1] = -8.0;
  X.matrix[1][2] = -8.0;
  X.matrix[1][3] = -8.0;
  X.matrix[2][0] = -8.0;
  X.matrix[2][1] = -8.0;
  X.matrix[2][2] = -8.0;
  X.matrix[2][3] = -8.0;
  X.matrix[3][0] = -8.0;
  X.matrix[3][1] = -8.0;
  X.matrix[3][2] = -8.0;
  X.matrix[3][3] = -8.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sub_matrix_04) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(5.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(-3.0, &B);

  s21_sub_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 8.0;
  X.matrix[0][1] = 8.0;
  X.matrix[0][2] = 8.0;
  X.matrix[0][3] = 8.0;
  X.matrix[1][0] = 8.0;
  X.matrix[1][1] = 8.0;
  X.matrix[1][2] = 8.0;
  X.matrix[1][3] = 8.0;
  X.matrix[2][0] = 8.0;
  X.matrix[2][1] = 8.0;
  X.matrix[2][2] = 8.0;
  X.matrix[2][3] = 8.0;
  X.matrix[3][0] = 8.0;
  X.matrix[3][1] = 8.0;
  X.matrix[3][2] = 8.0;
  X.matrix[3][3] = 8.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sub_matrix_05) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(4, 2, &B);
  s21_init_matrix(1.0, &B);

  s21_sub_matrix(&A, &B, &Z);

  s21_create_matrix(4, 2, &X);

  X.matrix[0][0] = 0.0;
  X.matrix[0][1] = 0.0;
  X.matrix[1][0] = 0.0;
  X.matrix[1][1] = 0.0;
  X.matrix[2][0] = 0.0;
  X.matrix[2][1] = 0.0;
  X.matrix[3][0] = 0.0;
  X.matrix[3][1] = 0.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sub_matrix_06) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(-1.0, &A);

  s21_create_matrix(4, 2, &B);
  s21_init_matrix(3.0, &B);

  s21_sub_matrix(&A, &B, &Z);

  s21_create_matrix(4, 2, &X);

  X.matrix[0][0] = -4.0;
  X.matrix[0][1] = -4.0;
  X.matrix[1][0] = -4.0;
  X.matrix[1][1] = -4.0;
  X.matrix[2][0] = -4.0;
  X.matrix[2][1] = -4.0;
  X.matrix[3][0] = -4.0;
  X.matrix[3][1] = -4.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sub_matrix_07) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(4.0, &A);

  s21_create_matrix(4, 2, &B);
  s21_init_matrix(-2.0, &B);

  s21_sub_matrix(&A, &B, &Z);

  s21_create_matrix(4, 2, &X);

  X.matrix[0][0] = 6.0;
  X.matrix[0][1] = 6.0;
  X.matrix[1][0] = 6.0;
  X.matrix[1][1] = 6.0;
  X.matrix[2][0] = 6.0;
  X.matrix[2][1] = 6.0;
  X.matrix[3][0] = 6.0;
  X.matrix[3][1] = 6.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_sub_matrix_08) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};

  s21_create_matrix(4, 2, &A);

  s21_create_matrix(4, 3, &B);

  res = s21_sub_matrix(&A, &B, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, ERROR_CALC);
}
END_TEST

START_TEST(s21_mult_number_01) {
  int res = 0;
  double number = 3.0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);

  s21_init_matrix(1.0, &A);

  s21_mult_number(&A, number, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 3.0;
  X.matrix[0][1] = 6.0;
  X.matrix[0][2] = 9.0;
  X.matrix[0][3] = 12.0;
  X.matrix[1][0] = 15.0;
  X.matrix[1][1] = 18.0;
  X.matrix[1][2] = 21.0;
  X.matrix[1][3] = 24.0;
  X.matrix[2][0] = 27.0;
  X.matrix[2][1] = 30.0;
  X.matrix[2][2] = 33.0;
  X.matrix[2][3] = 36.0;
  X.matrix[3][0] = 39.0;
  X.matrix[3][1] = 42.0;
  X.matrix[3][2] = 45.0;
  X.matrix[3][3] = 48.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_number_02) {
  int res = 0;
  double number = 5.0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(1.0, &A);

  s21_mult_number(&A, number, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 5.0;
  X.matrix[0][1] = 10.0;
  X.matrix[0][2] = 15.0;
  X.matrix[0][3] = 20.0;
  X.matrix[1][0] = 25.0;
  X.matrix[1][1] = 30.0;
  X.matrix[1][2] = 35.0;
  X.matrix[1][3] = 40.0;
  X.matrix[2][0] = 45.0;
  X.matrix[2][1] = 50.0;
  X.matrix[2][2] = 55.0;
  X.matrix[2][3] = 60.0;
  X.matrix[3][0] = 65.0;
  X.matrix[3][1] = 70.0;
  X.matrix[3][2] = 75.0;
  X.matrix[3][3] = 80.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_number_03) {
  int res = 0;
  double number = 2.0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(2.0, &A);

  s21_mult_number(&A, number, &Z);

  s21_create_matrix(4, 2, &X);

  X.matrix[0][0] = 4.0;
  X.matrix[0][1] = 6.0;
  X.matrix[1][0] = 8.0;
  X.matrix[1][1] = 10.0;
  X.matrix[2][0] = 12.0;
  X.matrix[2][1] = 14.0;
  X.matrix[3][0] = 16.0;
  X.matrix[3][1] = 18.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_number_04) {
  int res = 0;
  double number = -2.0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(2.0, &A);

  s21_mult_number(&A, number, &Z);

  s21_create_matrix(4, 2, &X);

  X.matrix[0][0] = -4.0;
  X.matrix[0][1] = -6.0;
  X.matrix[1][0] = -8.0;
  X.matrix[1][1] = -10.0;
  X.matrix[2][0] = -12.0;
  X.matrix[2][1] = -14.0;
  X.matrix[3][0] = -16.0;
  X.matrix[3][1] = -18.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_number_05) {
  int res = 0;
  double number = 2.0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(1, 1, &A);
  s21_init_matrix(2.0, &A);

  s21_mult_number(&A, number, &Z);

  s21_create_matrix(1, 1, &X);

  X.matrix[0][0] = 4.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_number_06) {
  int res = 0;
  double number = 2.0;
  matrix_t A = {0};
  matrix_t Z = {0};

  s21_create_matrix(0, 0, &A);

  res = s21_mult_number(&A, number, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, ERROR_INIT);
}
END_TEST

START_TEST(s21_mult_matrix_01) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(1.0, &B);

  s21_mult_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 90.0;
  X.matrix[0][1] = 100.0;
  X.matrix[0][2] = 110.0;
  X.matrix[0][3] = 120.0;
  X.matrix[1][0] = 202.0;
  X.matrix[1][1] = 228.0;
  X.matrix[1][2] = 254.0;
  X.matrix[1][3] = 280.0;
  X.matrix[2][0] = 314.0;
  X.matrix[2][1] = 356.0;
  X.matrix[2][2] = 398.0;
  X.matrix[2][3] = 440.0;
  X.matrix[3][0] = 426.0;
  X.matrix[3][1] = 484.0;
  X.matrix[3][2] = 542.0;
  X.matrix[3][3] = 600.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_matrix_02) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(1.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(-5.0, &B);

  s21_mult_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 30.0;
  X.matrix[0][1] = 40.0;
  X.matrix[0][2] = 50.0;
  X.matrix[0][3] = 60.0;
  X.matrix[1][0] = 46.0;
  X.matrix[1][1] = 72.0;
  X.matrix[1][2] = 98.0;
  X.matrix[1][3] = 124.0;
  X.matrix[2][0] = 62.0;
  X.matrix[2][1] = 104.0;
  X.matrix[2][2] = 146.0;
  X.matrix[2][3] = 188.0;
  X.matrix[3][0] = 78.0;
  X.matrix[3][1] = 136.0;
  X.matrix[3][2] = 194.0;
  X.matrix[3][3] = 252.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_matrix_03) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  s21_init_matrix(-5.0, &A);

  s21_create_matrix(4, 4, &B);
  s21_init_matrix(1.0, &B);

  s21_mult_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = -78.0;
  X.matrix[0][1] = -92.0;
  X.matrix[0][2] = -106.0;
  X.matrix[0][3] = -120.0;
  X.matrix[1][0] = 34.0;
  X.matrix[1][1] = 36.0;
  X.matrix[1][2] = 38.0;
  X.matrix[1][3] = 40.0;
  X.matrix[2][0] = 146.0;
  X.matrix[2][1] = 164.0;
  X.matrix[2][2] = 182.0;
  X.matrix[2][3] = 200.0;
  X.matrix[3][0] = 258.0;
  X.matrix[3][1] = 292.0;
  X.matrix[3][2] = 326.0;
  X.matrix[3][3] = 360.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_matrix_04) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 2, &A);
  s21_init_matrix(-5.0, &A);

  s21_create_matrix(2, 4, &B);
  s21_init_matrix(1.0, &B);

  s21_mult_matrix(&A, &B, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = -25.0;
  X.matrix[0][1] = -34.0;
  X.matrix[0][2] = -43.0;
  X.matrix[0][3] = -52.0;
  X.matrix[1][0] = -13.0;
  X.matrix[1][1] = -18.0;
  X.matrix[1][2] = -23.0;
  X.matrix[1][3] = -28.0;
  X.matrix[2][0] = -1.0;
  X.matrix[2][1] = -2.0;
  X.matrix[2][2] = -3.0;
  X.matrix[2][3] = -4.0;
  X.matrix[3][0] = 11.0;
  X.matrix[3][1] = 14.0;
  X.matrix[3][2] = 17.0;
  X.matrix[3][3] = 20.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_matrix_05) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(1, 1, &A);
  s21_init_matrix(-5.0, &A);

  s21_create_matrix(1, 1, &B);
  s21_init_matrix(1.0, &B);

  s21_mult_matrix(&A, &B, &Z);

  s21_create_matrix(1, 1, &X);

  X.matrix[0][0] = -5.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_mult_matrix_06) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};

  res = s21_mult_matrix(&A, &B, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, ERROR_INIT);
}
END_TEST

START_TEST(s21_mult_matrix_07) {
  int res = 0;
  matrix_t A = {0};
  matrix_t B = {0};
  matrix_t Z = {0};

  s21_create_matrix(2, 3, &A);
  s21_init_matrix(-5.0, &A);

  s21_create_matrix(2, 2, &B);
  s21_init_matrix(1.0, &B);

  res = s21_mult_matrix(&A, &B, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, ERROR_CALC);
}
END_TEST

START_TEST(s21_transpose_01) {
  int res = 0;
  matrix_t A = {0};

  res = s21_transpose(&A, &A);
  ck_assert_int_eq(res, ERROR_INIT);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_transpose_03) {
  int res = 0;
  matrix_t A = {0};
  matrix_t T = {0};
  matrix_t B = {0};

  s21_create_matrix(2, 3, &A);
  s21_init_matrix(1.0, &A);
  s21_create_matrix(3, 2, &B);
  B.matrix[0][0] = 1.0;
  B.matrix[0][1] = 4.0;
  B.matrix[1][0] = 2.0;
  B.matrix[1][1] = 5.0;
  B.matrix[2][0] = 3.0;
  B.matrix[2][1] = 6.0;

  res = s21_transpose(&A, &T);
  res = s21_eq_matrix(&T, &B);
  ck_assert_int_eq(res, SUCCESS);
  s21_remove_matrix(&A);
  s21_remove_matrix(&T);
  s21_remove_matrix(&B);
}
END_TEST

START_TEST(s21_determinant_01) {
  int res = 0;
  double determ = 0.0;
  matrix_t A = {NULL, 0, 0};

  res = s21_determinant(&A, &determ);
  ck_assert_int_eq(res, ERROR_INIT);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_determinant_02) {
  int res = 0;
  double determ = 0.0;
  matrix_t A = {0};
  s21_create_matrix(1, 2, &A);

  res = s21_determinant(&A, &determ);
  ck_assert_int_eq(res, ERROR_CALC);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_determinant_03) {
  double determ = 0.0;
  matrix_t A = {0};

  s21_create_matrix(1, 1, &A);
  s21_init_matrix(1.0, &A);

  s21_determinant(&A, &determ);
  ck_assert_double_eq(determ, 1.0);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_determinant_04) {
  double determ = 0.0;
  matrix_t A = {0};

  s21_create_matrix(3, 3, &A);
  A.matrix[0][0] = 4000.87;
  A.matrix[0][1] = 454.0;
  A.matrix[0][2] = 4.0;
  A.matrix[1][0] = 2.0;
  A.matrix[1][1] = 1.897;
  A.matrix[1][2] = 3.0;
  A.matrix[2][0] = 0.000087;
  A.matrix[2][1] = 2.5668;
  A.matrix[2][2] = 1.0;

  s21_determinant(&A, &determ);
  ck_assert_double_eq(determ, -24105.996724156);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_determinant_05) {
  double determ = 0.0;
  matrix_t A = {0};

  s21_create_matrix(2, 2, &A);
  A.matrix[0][0] = -677700.0;
  A.matrix[0][1] = 654.0;
  A.matrix[1][0] = 2.0;
  A.matrix[1][1] = -0.00001;

  s21_determinant(&A, &determ);
  ck_assert_double_eq(determ, -1301.223);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_determinant_06) {
  double determ = 0.0;
  matrix_t A = {0};

  s21_create_matrix(8, 8, &A);
  s21_init_matrix(1.0, &A);

  s21_determinant(&A, &determ);
  ck_assert_double_eq(determ, 0.0);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_calc_complements_01) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  A.matrix[0][0] = 112.0;
  A.matrix[0][1] = 243.0;
  A.matrix[0][2] = 3.0;
  A.matrix[0][3] = -8.0;
  A.matrix[1][0] = 47.0;
  A.matrix[1][1] = 51.0;
  A.matrix[1][2] = -66.0;
  A.matrix[1][3] = 99.0;
  A.matrix[2][0] = -74.0;
  A.matrix[2][1] = 85.0;
  A.matrix[2][2] = 97.0;
  A.matrix[2][3] = 63.0;
  A.matrix[3][0] = -13.0;
  A.matrix[3][1] = 79.0;
  A.matrix[3][2] = -99.0;
  A.matrix[3][3] = -121.0;

  s21_calc_complements(&A, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = -2879514.0;
  X.matrix[0][1] = -1236631.0;
  X.matrix[0][2] = -1685096.0;
  X.matrix[0][3] = 880697.0;
  X.matrix[1][0] = 1162090.0;
  X.matrix[1][1] = -714015.0;
  X.matrix[1][2] = 4046255.0;
  X.matrix[1][3] = -3901600.0;
  X.matrix[2][0] = 4362897.0;
  X.matrix[2][1] = -2049432.0;
  X.matrix[2][2] = -532912.0;
  X.matrix[2][3] = -1370781.0;
  X.matrix[3][0] = 3412773.0;
  X.matrix[3][1] = -1569493.0;
  X.matrix[3][2] = 3144517.0;
  X.matrix[3][3] = 1284666.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_calc_complements_02) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  A.matrix[0][0] = -1.0;
  A.matrix[0][1] = 2.0;
  A.matrix[0][2] = 7.0;
  A.matrix[0][3] = 9.0;
  A.matrix[1][0] = 1.0;
  A.matrix[1][1] = 0.0;
  A.matrix[1][2] = 0.0;
  A.matrix[1][3] = 0.0;
  A.matrix[2][0] = 47.0;
  A.matrix[2][1] = 13.0;
  A.matrix[2][2] = 17.0;
  A.matrix[2][3] = 21.0;
  A.matrix[3][0] = 22.0;
  A.matrix[3][1] = 7.0;
  A.matrix[3][2] = 1.0;
  A.matrix[3][3] = 3.0;

  s21_calc_complements(&A, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 0.0;
  X.matrix[0][1] = -30.0;
  X.matrix[0][2] = -108.0;
  X.matrix[0][3] = 106.0;
  X.matrix[1][0] = 138.0;
  X.matrix[1][1] = -726.0;
  X.matrix[1][2] = -1137.0;
  X.matrix[1][3] = 1061.0;
  X.matrix[2][0] = 0.0;
  X.matrix[2][1] = 12.0;
  X.matrix[2][2] = 57.0;
  X.matrix[2][3] = -47.0;
  X.matrix[3][0] = 0.0;
  X.matrix[3][1] = 6.0;
  X.matrix[3][2] = -75.0;
  X.matrix[3][3] = 57.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_calc_complements_03) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};

  s21_create_matrix(4, 3, &A);
  A.matrix[0][0] = -1.0;
  A.matrix[0][1] = 2.0;
  A.matrix[0][2] = 7.0;
  A.matrix[1][0] = 1.0;
  A.matrix[1][1] = 0.0;
  A.matrix[1][2] = 0.0;
  A.matrix[2][0] = 47.0;
  A.matrix[2][1] = 13.0;
  A.matrix[2][2] = 17.0;
  A.matrix[3][0] = 22.0;
  A.matrix[3][1] = 7.0;
  A.matrix[3][2] = 1.0;

  res = s21_calc_complements(&A, &Z);

  s21_remove_matrix(&A);

  ck_assert_int_eq(res, ERROR_CALC);
}
END_TEST

START_TEST(s21_calc_complements_04) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};

  res = s21_calc_complements(&A, &Z);

  ck_assert_int_eq(res, ERROR_INIT);

  s21_remove_matrix(&A);
  s21_remove_matrix(&Z);
}
END_TEST

START_TEST(s21_inverse_matrix_01) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(4, 4, &A);
  A.matrix[0][0] = -1.0;
  A.matrix[0][1] = 2.0;
  A.matrix[0][2] = 7.0;
  A.matrix[0][3] = 9.0;
  A.matrix[1][0] = 1.0;
  A.matrix[1][1] = 0.0;
  A.matrix[1][2] = 0.0;
  A.matrix[1][3] = 0.0;
  A.matrix[2][0] = 47.0;
  A.matrix[2][1] = 13.0;
  A.matrix[2][2] = 17.0;
  A.matrix[2][3] = 21.0;
  A.matrix[3][0] = 22.0;
  A.matrix[3][1] = 7.0;
  A.matrix[3][2] = 1.0;
  A.matrix[3][3] = 3.0;

  s21_inverse_matrix(&A, &Z);

  s21_create_matrix(4, 4, &X);

  X.matrix[0][0] = 0.0;
  X.matrix[0][1] = 1.0;
  X.matrix[0][2] = 0.0;
  X.matrix[0][3] = 0.0;
  X.matrix[1][0] = -5.0 / 23.0;
  X.matrix[1][1] = -121.0 / 23.0;
  X.matrix[1][2] = 2.0 / 23.0;
  X.matrix[1][3] = 1.0 / 23.0;
  X.matrix[2][0] = -18.0 / 23.0;
  X.matrix[2][1] = -379.0 / 46.0;
  X.matrix[2][2] = 19.0 / 46.0;
  X.matrix[2][3] = -25.0 / 46.0;
  X.matrix[3][0] = 53.0 / 69.0;
  X.matrix[3][1] = 1061.0 / 138.0;
  X.matrix[3][2] = -47.0 / 138.0;
  X.matrix[3][3] = 19.0 / 46.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_inverse_matrix_02) {
  int res;
  matrix_t A = {0};
  matrix_t Z = {0};

  s21_create_matrix(1, 1, &A);
  A.matrix[0][0] = 2;

  res = s21_inverse_matrix(&A, &Z);

  ck_assert_double_eq_tol(Z.matrix[0][0], 1.0 / A.matrix[0][0], 1e-7);
  ck_assert_int_eq(res, 0);

  s21_remove_matrix(&A);
  s21_remove_matrix(&Z);
}
END_TEST

START_TEST(s21_inverse_matrix_03) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};

  s21_create_matrix(3, 3, &A);
  s21_init_matrix(1.0, &A);

  res = s21_inverse_matrix(&A, &Z);
  ck_assert_int_eq(res, ERROR_CALC);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_inverse_matrix_04) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};

  s21_create_matrix(3, 2, &A);
  s21_init_matrix(1.0, &A);

  res = s21_inverse_matrix(&A, &Z);
  ck_assert_int_eq(res, ERROR_CALC);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(s21_inverse_matrix_05) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};

  s21_create_matrix(3, 3, &A);
  s21_init_matrix(1.0, &A);

  res = s21_inverse_matrix(&A, &Z);

  ck_assert_int_eq(res, ERROR_CALC);
  s21_remove_matrix(&A);
  s21_remove_matrix(&Z);
}
END_TEST

START_TEST(s21_inverse_matrix_06) {
  int res = 0;
  matrix_t A = {0};
  matrix_t Z = {0};
  matrix_t X = {0};

  s21_create_matrix(3, 3, &A);
  A.matrix[0][0] = 1.0;
  A.matrix[0][1] = 2.0;
  A.matrix[0][2] = 3.0;
  A.matrix[1][0] = 4.0;
  A.matrix[1][1] = 5.0;
  A.matrix[1][2] = 6.0;
  A.matrix[2][0] = 8.0;
  A.matrix[2][1] = 6.0;
  A.matrix[2][2] = 9.0;

  s21_inverse_matrix(&A, &Z);

  s21_create_matrix(3, 3, &X);

  X.matrix[0][0] = -3.0 / 5.0;
  X.matrix[0][1] = 0.0;
  X.matrix[0][2] = 1.0 / 5.0;
  X.matrix[1][0] = -4.0 / 5.0;
  X.matrix[1][1] = 1.0;
  X.matrix[1][2] = -2.0 / 5.0;
  X.matrix[2][0] = 16.0 / 15.0;
  X.matrix[2][1] = -2.0 / 3.0;
  X.matrix[2][2] = 1.0 / 5.0;

  res = s21_eq_matrix(&X, &Z);

  s21_remove_matrix(&A);
  s21_remove_matrix(&X);
  s21_remove_matrix(&Z);

  ck_assert_int_eq(res, SUCCESS);
}
END_TEST

START_TEST(s21_calc_compl_2) {
  matrix_t a = {0};
  s21_create_matrix(3, 3, &a);
  matrix_t res = {0};
  s21_create_matrix(3, 3, &res);
  matrix_t m;
  res.matrix[0][0] = 0;
  res.matrix[0][1] = 10;
  res.matrix[0][2] = -20;
  res.matrix[1][0] = 4;
  res.matrix[1][1] = -14;
  res.matrix[1][2] = 8;
  res.matrix[2][0] = -8;
  res.matrix[2][1] = -2;
  res.matrix[2][2] = 4;

  a.matrix[0][0] = 1;
  a.matrix[0][1] = 2;
  a.matrix[0][2] = 3;
  a.matrix[1][0] = 0;
  a.matrix[1][1] = 4;
  a.matrix[1][2] = 2;
  a.matrix[2][0] = 5;
  a.matrix[2][1] = 2;
  a.matrix[2][2] = 1;
  s21_calc_complements(&a, &m);
  ck_assert_int_eq(s21_eq_matrix(&res, &m), SUCCESS);
  s21_remove_matrix(&m);
  s21_remove_matrix(&a);
  s21_remove_matrix(&res);
}
END_TEST
START_TEST(s21_calc_compl_1) {
  matrix_t A, B, C;
  s21_create_matrix(3, 3, &A);
  s21_create_matrix(3, 3, &C);
  A.matrix[0][0] = 1.0;
  A.matrix[0][1] = 2.0;
  A.matrix[0][2] = 3.0;
  A.matrix[1][0] = 0.0;
  A.matrix[1][1] = 4.0;
  A.matrix[1][2] = 2.0;
  A.matrix[2][0] = 5.0;
  A.matrix[2][1] = 2.0;
  A.matrix[2][2] = 1.0;
  s21_calc_complements(&A, &B);
  C.matrix[0][0] = 0.0;
  C.matrix[0][1] = 10.0;
  C.matrix[0][2] = -20.0;
  C.matrix[1][0] = 4.0;
  C.matrix[1][1] = -14.0;
  C.matrix[1][2] = 8.0;
  C.matrix[2][0] = -8.0;
  C.matrix[2][1] = -2.0;
  C.matrix[2][2] = 4.0;
  int res = s21_eq_matrix(&B, &C);
  ck_assert_int_eq(res, SUCCESS);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&C);
}
END_TEST

START_TEST(empty) {
  matrix_t a = {0};
  matrix_t b = {0};
  ck_assert_int_eq(s21_calc_complements(&a, &b), INCORRECT_MATRIX);
}
END_TEST

START_TEST(size_mismatch) {
  matrix_t a = {0};
  matrix_t b = {0};
  s21_create_matrix(1, 2, &a);
  ck_assert_int_eq(s21_calc_complements(&a, &b), CALCULATION_ERROR);
  s21_remove_matrix(&a);
}
END_TEST

START_TEST(complements) {
  const int size = 3;
  matrix_t m = {0};
  s21_create_matrix(size, size, &m);
  m.matrix[0][0] = 1;
  m.matrix[0][1] = 2;
  m.matrix[0][2] = 3;
  m.matrix[1][1] = 4;
  m.matrix[1][2] = 2;
  m.matrix[2][0] = 5;
  m.matrix[2][1] = 2;
  m.matrix[2][2] = 1;

  matrix_t expected = {0};
  s21_create_matrix(size, size, &expected);
  expected.matrix[0][1] = 10;
  expected.matrix[0][2] = -20;
  expected.matrix[1][0] = 4;
  expected.matrix[1][1] = -14;
  expected.matrix[1][2] = 8;
  expected.matrix[2][0] = -8;
  expected.matrix[2][1] = -2;
  expected.matrix[2][2] = 4;

  matrix_t res = {0};
  s21_calc_complements(&m, &res);

  ck_assert_int_eq(s21_eq_matrix(&expected, &res), SUCCESS);
  s21_remove_matrix(&m);
  s21_remove_matrix(&res);
  s21_remove_matrix(&expected);
}
END_TEST

START_TEST(create_1) {
  matrix_t A;
  int rows = 0;
  int cols = 1;
  int res = s21_create_matrix(rows, cols, &A);
  ck_assert_int_eq(res, INCORRECT_MATRIX);
}
END_TEST

START_TEST(create_2) {
  int rows = 10;
  int cols = 10;
  int res = s21_create_matrix(rows, cols, NULL);
  ck_assert_int_eq(res, INCORRECT_MATRIX);
}
END_TEST

START_TEST(create_matrix) {
  const int rows = rand() % 100 + 1;
  const int cols = rand() % 100 + 1;
  matrix_t m = {0};
  s21_create_matrix(rows, cols, &m);
  for (int i = 0; i < rows; i++) {
    for (int j = 0; j < cols; j++) {
      m.matrix[i][j] = 0;
      ck_assert_ldouble_eq_tol(0, m.matrix[i][j], 1e-06);
    }
  }
  ck_assert_int_eq(m.rows, rows);
  ck_assert_int_eq(m.columns, cols);
  s21_remove_matrix(&m);
}
END_TEST

START_TEST(no_rows) {
  const int rows = 0;
  const int cols = 10;
  matrix_t m = {0};
  ck_assert_int_eq(s21_create_matrix(rows, cols, &m), INCORRECT_MATRIX);
}
END_TEST

START_TEST(no_cols) {
  const int rows = 10;
  const int cols = 0;

  matrix_t m = {0};
  ck_assert_int_eq(s21_create_matrix(rows, cols, &m), INCORRECT_MATRIX);
}
END_TEST

START_TEST(test_create_matrix_code_0) {
  matrix_t A = {0};
  ck_assert_int_eq(s21_create_matrix(2, 2, &A), 0);
  s21_remove_matrix(&A);

  matrix_t B = {0};
  ck_assert_int_eq(s21_create_matrix(3, 3, &B), 0);
  s21_remove_matrix(&B);

  matrix_t C = {0};
  ck_assert_int_eq(s21_create_matrix(4, 4, &C), 0);
  s21_remove_matrix(&C);

  matrix_t D = {0};
  ck_assert_int_eq(s21_create_matrix(4, 7, &D), 0);
  s21_remove_matrix(&D);

  matrix_t F = {0};
  ck_assert_int_eq(s21_create_matrix(6, 7, &F), 0);
  s21_remove_matrix(&F);

  matrix_t G = {0};
  ck_assert_int_eq(s21_create_matrix(10, 10, &G), 0);
  s21_remove_matrix(&G);
}
END_TEST

START_TEST(test_create_matrix_code_1) {
  matrix_t A = {0};
  ck_assert_int_eq(s21_create_matrix(2, -3, &A), 1);

  matrix_t B = {0};
  ck_assert_int_eq(s21_create_matrix(-2, -4, &B), 1);
}
END_TEST

START_TEST(determinant1) {
  const int size = 5;
  matrix_t m = {0};
  s21_create_matrix(size, size, &m);

  for (int i = 0; i < size; i++)
    for (int j = 0; j < size; j++) m.matrix[i][j] = j;
  double res = 0;
  int code = s21_determinant(&m, &res);
  ck_assert_double_eq_tol(res, 0, 1e-6);
  ck_assert_int_eq(code, OK);

  s21_remove_matrix(&m);
}
END_TEST

START_TEST(determinant2) {
  const int size = 4;
  matrix_t m = {0};
  s21_create_matrix(size, size, &m);

  for (int i = 0; i < size; i++)
    for (int j = 0; j < size; j++) m.matrix[i][j] = j + i;

  double res = 0;
  int code = s21_determinant(&m, &res);
  ck_assert_double_eq_tol(res, 0, 1e-6);
  ck_assert_int_eq(code, OK);

  s21_remove_matrix(&m);
}
END_TEST

START_TEST(determinant3) {
  const int size = 5;
  matrix_t m = {0};
  s21_create_matrix(size, size, &m);
  m.matrix[0][1] = 6;
  m.matrix[0][2] = -2;
  m.matrix[0][3] = -1;
  m.matrix[0][4] = 5;
  m.matrix[1][3] = -9;
  m.matrix[1][4] = -7;
  m.matrix[2][1] = 15;
  m.matrix[2][2] = 35;
  m.matrix[3][1] = -1;
  m.matrix[3][2] = -11;
  m.matrix[3][3] = -2;
  m.matrix[3][4] = 1;
  m.matrix[4][0] = -2;
  m.matrix[4][1] = -2;
  m.matrix[4][2] = 3;
  m.matrix[4][4] = -2;

  double res = 0;
  int code = s21_determinant(&m, &res);
  ck_assert_double_eq_tol(res, 2480, 1e-6);
  ck_assert_int_eq(code, OK);

  s21_remove_matrix(&m);
}
END_TEST

START_TEST(determinant4) {
  const int size = 3;
  matrix_t m = {0};
  s21_create_matrix(size, size, &m);
  m.matrix[0][0] = 2;
  m.matrix[0][1] = 3;
  m.matrix[0][2] = 1;
  m.matrix[1][0] = 7;
  m.matrix[1][1] = 4;
  m.matrix[1][2] = 1;
  m.matrix[2][0] = 9;
  m.matrix[2][1] = -2;
  m.matrix[2][2] = 1;

  double res = 0;
  int code = s21_determinant(&m, &res);
  ck_assert_double_eq_tol(res, -32, 1e-6);
  ck_assert_int_eq(code, OK);

  s21_remove_matrix(&m);
}
END_TEST

START_TEST(determinant5) {
  const int size = 2;
  matrix_t m = {0};
  s21_create_matrix(size, size, &m);
  m.matrix[0][0] = -5;
  m.matrix[0][1] = -4;
  m.matrix[1][0] = -2;
  m.matrix[1][1] = -3;

  double res = 0;
  int code = s21_determinant(&m, &res);
  ck_assert_double_eq_tol(res, 7, 1e-6);
  ck_assert_int_eq(code, OK);

  s21_remove_matrix(&m);
}
END_TEST

START_TEST(test_determinant_code_0) {
  matrix_t A = {0};
  double res_0 = 0;
  s21_create_matrix(2, 2, &A);

  ck_assert_int_eq(s21_determinant(&A, &res_0), 0);

  ck_assert_double_eq(res_0, 0.0);

  s21_remove_matrix(&A);

  //
  matrix_t D = {0};
  s21_create_matrix(3, 3, &D);
  double res_3 = 0;

  D.matrix[0][0] = 4000.87;
  D.matrix[0][1] = 454.0;
  D.matrix[0][2] = 4.0;
  D.matrix[1][0] = 2.0;
  D.matrix[1][1] = 1.897;
  D.matrix[1][2] = 3.0;
  D.matrix[2][0] = 0.000087;
  D.matrix[2][1] = 2.5668;
  D.matrix[2][2] = 1.0;

  ck_assert_int_eq(s21_determinant(&D, &res_3), 0);

  ck_assert_double_eq_tol(res_3, -24105.996724, 0.000001);

  s21_remove_matrix(&D);
  //
  matrix_t E = {0};
  s21_create_matrix(2, 2, &E);
  double res_4 = 0;

  E.matrix[0][0] = -677700.0;
  E.matrix[0][1] = 654.0;
  E.matrix[1][0] = 2.0;
  E.matrix[1][1] = -0.00001;

  ck_assert_int_eq(s21_determinant(&E, &res_4), 0);

  ck_assert_double_eq_tol(res_4, -1301.223, 0.000001);

  s21_remove_matrix(&E);
  //
  matrix_t F = {0};
  s21_create_matrix(1, 1, &F);
  double res_5 = 0;

  F.matrix[0][0] = -6.0;

  ck_assert_int_eq(s21_determinant(&F, &res_5), 0);

  ck_assert_double_eq_tol(res_5, -6, 0.000001);

  s21_remove_matrix(&F);
}
END_TEST

START_TEST(test_determinant_code_1) {
  double res_0 = 0.0;
  matrix_t A = {NULL, 0, 0};

  ck_assert_int_eq(s21_determinant(&A, &res_0), 1);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(test_determinant_code_2) {
  double res_0 = 0.0;
  matrix_t A = {0};
  s21_create_matrix(1, 2, &A);

  ck_assert_int_eq(s21_determinant(&A, &res_0), 2);
  s21_remove_matrix(&A);
  ///
  matrix_t B = {0};

  s21_create_matrix(2, 4, &B);
  double res_1 = 0;

  ck_assert_int_eq(s21_determinant(&B, &res_1), 2);

  s21_remove_matrix(&B);
}
END_TEST

START_TEST(test_s21_eq_matrix_1) {
  double count = 1.0;
  matrix_t A;
  matrix_t B;
  s21_create_matrix(3, 3, &A);
  s21_create_matrix(3, 3, &B);
  for (int i = 0; i < A.rows; i++) {
    for (int j = 0; j < A.columns; j++) {
      A.matrix[i][j] = count;
      B.matrix[i][j] = count;
      count = count + 1.0;
    }
  }
  int res = s21_eq_matrix(&A, &B);
  ck_assert_int_eq(res, 1);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
}
END_TEST

START_TEST(test_s21_eq_matrix_2) {
  double count = 1.0;
  matrix_t A;
  matrix_t B;
  s21_create_matrix(3, 1, &A);
  s21_create_matrix(3, 1, &B);
  for (int i = 0; i < A.rows; i++) {
    for (int j = 0; j < A.columns; j++) {
      A.matrix[i][j] = count;
      B.matrix[i][j] = count;
      count = count + 1.0;
    }
  }
  int res = s21_eq_matrix(&A, &B);
  ck_assert_int_eq(res, 1);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
}
END_TEST

START_TEST(test_s21_eq_matrix_3) {
  double count = 1.0;
  matrix_t A;
  matrix_t B;
  s21_create_matrix(3, 3, &A);
  s21_create_matrix(3, 3, &B);
  for (int i = 0; i < A.rows; i++) {
    for (int j = 0; j < A.columns; j++) {
      A.matrix[i][j] = count;
      B.matrix[i][j] = count;
      count = count + 1.0;
    }
  }
  int res = s21_eq_matrix(&A, &B);
  ck_assert_int_eq(res, 1);
  B.matrix[2][2] += 0.0000009;
  res = s21_eq_matrix(&A, &B);
  ck_assert_int_eq(res, 0);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
}
END_TEST

START_TEST(test_s21_eq_matrix_4) {
  double count = 1.0;
  matrix_t A;
  matrix_t B;
  s21_create_matrix(3, 3, &A);
  s21_create_matrix(3, 3, &B);
  for (int i = 0; i < A.rows; i++) {
    for (int j = 0; j < A.columns; j++) {
      A.matrix[i][j] = count;
      B.matrix[i][j] = count + 1.0;
      count = count + 1.0;
    }
  }
  int res = s21_eq_matrix(&A, &B);
  ck_assert_int_eq(res, 0);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
}
END_TEST

START_TEST(test_s21_eq_matrix_5) {
  matrix_t A;
  matrix_t B;
  s21_create_matrix(3, 1, &A);
  s21_create_matrix(3, 3, &B);
  int res = s21_eq_matrix(&A, &B);
  ck_assert_int_eq(res, 0);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
}
END_TEST

// START_TEST(test_s21_eq_matrix_6) {
//   matrix_t A;
//   matrix_t B;
//   s21_create_matrix(3, 1, &A);
//   s21_create_matrix(-1, 1, &B);
//   int res = s21_eq_matrix(&A, &B);
//   ck_assert_int_eq(res, 0);
//   s21_remove_matrix(&A);
//   s21_remove_matrix(&B);
// }
// END_TEST

START_TEST(test_inverse_matrix_code_0) {
  matrix_t A = {0}, R_0, X_0 = {0};

  s21_create_matrix(3, 3, &A);
  s21_create_matrix(3, 3, &X_0);
  A.matrix[0][0] = 2;
  A.matrix[0][1] = 5;
  A.matrix[0][2] = 7;
  A.matrix[1][0] = 6;
  A.matrix[1][1] = 3;
  A.matrix[1][2] = 4;
  A.matrix[2][0] = 5;
  A.matrix[2][1] = -2;
  A.matrix[2][2] = -3;

  ck_assert_int_eq(s21_inverse_matrix(&A, &R_0), 0);

  X_0.matrix[0][0] = 1;
  X_0.matrix[0][1] = -1;
  X_0.matrix[0][2] = 1;
  X_0.matrix[1][0] = -38;
  X_0.matrix[1][1] = 41;
  X_0.matrix[1][2] = -34;
  X_0.matrix[2][0] = 27;
  X_0.matrix[2][1] = -29;
  X_0.matrix[2][2] = 24;

  ck_assert_int_eq(s21_eq_matrix(&R_0, &X_0), 1);

  s21_remove_matrix(&A);
  s21_remove_matrix(&R_0);
  s21_remove_matrix(&X_0);

  matrix_t B, R_1, X_1;
  s21_create_matrix(3, 3, &B);
  s21_create_matrix(3, 3, &X_1);
  B.matrix[0][0] = 1.0;
  B.matrix[0][1] = 2.0;
  B.matrix[0][2] = 3.0;
  B.matrix[1][0] = 4.0;
  B.matrix[1][1] = 5.0;
  B.matrix[1][2] = 6.0;
  B.matrix[2][0] = 8.0;
  B.matrix[2][1] = 6.0;
  B.matrix[2][2] = 9.0;

  ck_assert_int_eq(s21_inverse_matrix(&B, &R_1), 0);

  X_1.matrix[0][0] = -3.0 / 5.0;
  X_1.matrix[0][1] = 0.0;
  X_1.matrix[0][2] = 1.0 / 5.0;
  X_1.matrix[1][0] = -4.0 / 5.0;
  X_1.matrix[1][1] = 1.0;
  X_1.matrix[1][2] = -2.0 / 5.0;
  X_1.matrix[2][0] = 16.0 / 15.0;
  X_1.matrix[2][1] = -2.0 / 3.0;
  X_1.matrix[2][2] = 1.0 / 5.0;

  ck_assert_double_eq(s21_eq_matrix(&R_1, &X_1), 1);

  s21_remove_matrix(&B);
  s21_remove_matrix(&R_1);
  s21_remove_matrix(&X_1);
  //
  matrix_t C = {0}, R_2 = {0}, X_2 = {0};
  s21_create_matrix(4, 4, &C);
  s21_create_matrix(4, 4, &X_2);
  C.matrix[0][0] = -1.0;
  C.matrix[0][1] = 2.0;
  C.matrix[0][2] = 7.0;
  C.matrix[0][3] = 9.0;
  C.matrix[1][0] = 1.0;
  C.matrix[1][1] = 0.0;
  C.matrix[1][2] = 0.0;
  C.matrix[1][3] = 0.0;
  C.matrix[2][0] = 47.0;
  C.matrix[2][1] = 13.0;
  C.matrix[2][2] = 17.0;
  C.matrix[2][3] = 21.0;
  C.matrix[3][0] = 22.0;
  C.matrix[3][1] = 7.0;
  C.matrix[3][2] = 1.0;
  C.matrix[3][3] = 3.0;
  ck_assert_int_eq(s21_inverse_matrix(&C, &R_2), 0);
  X_2.matrix[0][0] = 0.0;
  X_2.matrix[0][1] = 1.0;
  X_2.matrix[0][2] = 0.0;
  X_2.matrix[0][3] = 0.0;
  X_2.matrix[1][0] = -5.0 / 23.0;
  X_2.matrix[1][1] = -121.0 / 23.0;
  X_2.matrix[1][2] = 2.0 / 23.0;
  X_2.matrix[1][3] = 1.0 / 23.0;
  X_2.matrix[2][0] = -18.0 / 23.0;
  X_2.matrix[2][1] = -379.0 / 46.0;
  X_2.matrix[2][2] = 19.0 / 46.0;
  X_2.matrix[2][3] = -25.0 / 46.0;
  X_2.matrix[3][0] = 53.0 / 69.0;
  X_2.matrix[3][1] = 1061.0 / 138.0;
  X_2.matrix[3][2] = -47.0 / 138.0;
  X_2.matrix[3][3] = 19.0 / 46.0;

  ck_assert_double_eq(s21_eq_matrix(&R_2, &X_2), 1);

  s21_remove_matrix(&C);
  s21_remove_matrix(&R_2);
  s21_remove_matrix(&X_2);
  //
  matrix_t D = {0}, R_3 = {0}, X_3 = {0};
  s21_create_matrix(2, 2, &D);
  s21_create_matrix(2, 2, &X_3);

  D.matrix[0][0] = 1.0;
  D.matrix[0][1] = 20.0;
  D.matrix[1][0] = 2.0;
  D.matrix[1][1] = 50.0;

  ck_assert_int_eq(s21_inverse_matrix(&D, &R_3), 0);

  X_3.matrix[0][0] = 5.0;
  X_3.matrix[0][1] = -2.0;
  X_3.matrix[1][0] = -0.2;
  X_3.matrix[1][1] = 0.1;

  ck_assert_double_eq(s21_eq_matrix(&R_3, &X_3), 1);

  s21_remove_matrix(&D);
  s21_remove_matrix(&R_3);
  s21_remove_matrix(&X_3);
}
END_TEST

START_TEST(s21_inverse_2) {
  matrix_t A, B, C;
  s21_create_matrix(3, 3, &A);
  s21_create_matrix(3, 3, &C);
  C.matrix[0][0] = 44300.0 / 367429.0;
  C.matrix[0][1] = -236300.0 / 367429.0;
  C.matrix[0][2] = 200360.0 / 367429.0;
  C.matrix[1][0] = 20600.0 / 367429.0;
  C.matrix[1][1] = 56000.0 / 367429.0;
  C.matrix[1][2] = -156483.0 / 367429.0;
  C.matrix[2][0] = 30900.0 / 367429.0;
  C.matrix[2][1] = 84000.0 / 367429.0;
  C.matrix[2][2] = -51010.0 / 367429.0;
  A.matrix[0][0] = 2.8;
  A.matrix[0][1] = 1.3;
  A.matrix[0][2] = 7.01;
  A.matrix[1][0] = -1.03;
  A.matrix[1][1] = -2.3;
  A.matrix[1][2] = 3.01;
  A.matrix[2][0] = 0;
  A.matrix[2][1] = -3;
  A.matrix[2][2] = 2;
  s21_inverse_matrix(&A, &B);
  int res = s21_eq_matrix(&B, &C);
  ck_assert_int_eq(res, 1);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&C);
}

END_TEST

START_TEST(s21_inverse_1) {
  matrix_t A, C;
  s21_create_matrix(3, 3, &A);
  s21_create_matrix(3, 3, &C);
  C.matrix[0][0] = 1.0;
  C.matrix[0][1] = -1.0;
  C.matrix[0][2] = 1.0;
  C.matrix[1][0] = -38.0;
  C.matrix[1][1] = 41.0;
  C.matrix[1][2] = -34.0;
  C.matrix[2][0] = 27.0;
  C.matrix[2][1] = -29.0;
  C.matrix[2][2] = 24.0;
  A.matrix[0][0] = 2.0;
  A.matrix[0][1] = 5.0;
  A.matrix[0][2] = 7.0;
  A.matrix[1][0] = 6.0;
  A.matrix[1][1] = 3.0;
  A.matrix[1][2] = 4.0;
  A.matrix[2][0] = 5.0;
  A.matrix[2][1] = -2.0;
  A.matrix[2][2] = -3.0;
  matrix_t B;
  s21_inverse_matrix(&A, &B);
  int res = s21_eq_matrix(&B, &C);
  ck_assert_int_eq(res, 1);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&C);
}
END_TEST

START_TEST(test_one_by_one) {
  matrix_t m = {0};
  matrix_t result = {0};
  int codec = s21_create_matrix(1, 1, &m);
  if (!codec) {
    m.matrix[0][0] = 1431.12312331;
    int code = s21_inverse_matrix(&m, &result);
    ck_assert_int_eq(result.matrix[0][0] == (1.0 / m.matrix[0][0]), 1);
    ck_assert_int_eq(code, OK);
    s21_remove_matrix(&m);
    s21_remove_matrix(&result);
  }
}
END_TEST

START_TEST(test_zero_det) {
  matrix_t m = {0};
  matrix_t result = {0};
  int codec = s21_create_matrix(1, 1, &m);
  if (!codec) {
    int code = s21_inverse_matrix(&m, &result);
    ck_assert_int_eq(code, CALCULATION_ERROR);
    s21_remove_matrix(&m);
  }
}
END_TEST

START_TEST(test_incorrect) {
  matrix_t m = {0};
  matrix_t result = {0};
  int code = s21_inverse_matrix(&m, &result);
  ck_assert_int_eq(code, INCORRECT_MATRIX);
}
END_TEST

START_TEST(test_not_sqare) {
  matrix_t m = {0};
  matrix_t result = {0};
  int codec = s21_create_matrix(1, 4, &m);
  if (!codec) {
    int code = s21_inverse_matrix(&m, &result);
    ck_assert_int_eq(code, CALCULATION_ERROR);
    s21_remove_matrix(&m);
  }
}
END_TEST

START_TEST(test_normal) {
  matrix_t m = {0};
  matrix_t expected = {0};
  int codec1, codec2;
  codec1 = s21_create_matrix(3, 3, &m);
  if (!codec1) codec2 = s21_create_matrix(3, 3, &expected);

  if (!codec1 && !codec2) {
    m.matrix[0][0] = 2;
    m.matrix[0][1] = 5;
    m.matrix[0][2] = 7;

    m.matrix[1][0] = 6;
    m.matrix[1][1] = 3;
    m.matrix[1][2] = 4;

    m.matrix[2][0] = 5;
    m.matrix[2][1] = -2;
    m.matrix[2][2] = -3;

    expected.matrix[0][0] = 1;
    expected.matrix[0][1] = -1;
    expected.matrix[0][2] = 1;

    expected.matrix[1][0] = -38;
    expected.matrix[1][1] = 41;
    expected.matrix[1][2] = -34;

    expected.matrix[2][0] = 27;
    expected.matrix[2][1] = -29;
    expected.matrix[2][2] = 24;
    matrix_t result = {0};
    int code = s21_inverse_matrix(&m, &result);

    ck_assert_int_eq(s21_eq_matrix(&result, &expected), SUCCESS);
    ck_assert_int_eq(code, OK);

    s21_remove_matrix(&m);
    s21_remove_matrix(&result);
    s21_remove_matrix(&expected);
  }
}
END_TEST

START_TEST(inverse) {
  const int size = 3;
  matrix_t m = {0};
  s21_create_matrix(size, size, &m);

  m.matrix[0][0] = 2;
  m.matrix[0][1] = 5;
  m.matrix[0][2] = 7;
  m.matrix[1][0] = 6;
  m.matrix[1][1] = 3;
  m.matrix[1][2] = 4;
  m.matrix[2][0] = 5;
  m.matrix[2][1] = -2;
  m.matrix[2][2] = -3;

  matrix_t res = {0};
  s21_inverse_matrix(&m, &res);

  matrix_t expected = {0};
  s21_create_matrix(size, size, &expected);
  expected.matrix[0][0] = 1;
  expected.matrix[0][1] = -1;
  expected.matrix[0][2] = 1;
  expected.matrix[1][0] = -38;
  expected.matrix[1][1] = 41;
  expected.matrix[1][2] = -34;
  expected.matrix[2][0] = 27;
  expected.matrix[2][1] = -29;
  expected.matrix[2][2] = 24;

  ck_assert_int_eq(s21_eq_matrix(&expected, &res), SUCCESS);

  s21_remove_matrix(&expected);
  s21_remove_matrix(&res);
  s21_remove_matrix(&m);
}
END_TEST

START_TEST(inverse_1) {
  int answer = s21_inverse_matrix(NULL, NULL);
  ck_assert_int_eq(answer, 1);
}
END_TEST

// START_TEST(inverse_2) {
//   matrix_t A;
//   matrix_t B;
//   s21_create_matrix(10, 10, &A);
//   A.rows = 0;
//   int answer = s21_inverse_matrix(&A, &B);
//   ck_assert_int_eq(answer, 1);
//   s21_remove_matrix(&A);
// }
// END_TEST

START_TEST(inverse_3) {
  matrix_t A;
  matrix_t B;
  s21_create_matrix(10, 9, &A);
  int answer = s21_inverse_matrix(&A, &B);
  ck_assert_int_eq(answer, 2);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(inverse_4) {
  matrix_t A;
  matrix_t B;
  matrix_t C;
  s21_create_matrix(1, 1, &A);
  s21_create_matrix(1, 1, &C);
  A.matrix[0][0] = 42.12849;
  C.matrix[0][0] = 1 / 42.12849;
  int answer = s21_inverse_matrix(&A, &B);
  ck_assert_double_eq(s21_eq_matrix(&B, &C), 1);
  ck_assert_int_eq(answer, 0);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&C);
}
END_TEST

START_TEST(test_s21_inverse_matrix_1) {
  matrix_t A;
  matrix_t B;
  s21_create_matrix(3, 3, &A);
  A.matrix[0][0] = 2;
  A.matrix[0][1] = 5;
  A.matrix[0][2] = 7;

  A.matrix[1][0] = 6;
  A.matrix[1][1] = 3;
  A.matrix[1][2] = 4;

  A.matrix[2][0] = 5;
  A.matrix[2][1] = -2;
  A.matrix[2][2] = -3;

  int res = s21_inverse_matrix(&A, &B);
  ck_assert_int_eq(res, 0);
  ck_assert_int_eq(B.matrix[0][0], 1);
  ck_assert_int_eq(B.matrix[0][1], -1);
  ck_assert_int_eq(B.matrix[0][2], 1);
  ck_assert_int_eq(B.matrix[1][0], -38);
  ck_assert_int_eq(B.matrix[1][1], 41);
  ck_assert_int_eq(B.matrix[1][2], -34);
  ck_assert_int_eq(B.matrix[2][0], 27);
  ck_assert_int_eq(B.matrix[2][1], -29);
  ck_assert_int_eq(B.matrix[2][2], 24);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
}
END_TEST

START_TEST(test_s21_inverse_matrix_2) {
  matrix_t A;
  matrix_t B;
  s21_create_matrix(3, 3, &A);
  A.matrix[0][0] = 3;
  A.matrix[0][1] = 2;
  A.matrix[0][2] = 2;

  A.matrix[1][0] = 2;
  A.matrix[1][1] = 2;
  A.matrix[1][2] = 8;

  A.matrix[2][0] = 3;
  A.matrix[2][1] = 2;
  A.matrix[2][2] = 2;

  int res = s21_inverse_matrix(&A, &B);
  ck_assert_int_eq(res, 2);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(test_s21_inverse_matrix_3) {
  matrix_t A;
  matrix_t B;
  s21_create_matrix(3, 2, &A);

  int res = s21_inverse_matrix(&A, &B);
  ck_assert_int_eq(res, 2);
  s21_remove_matrix(&A);
}
END_TEST

START_TEST(simple_mult) {
  const int rows = 2;
  const int cols = 3;
  matrix_t m = {0};
  s21_create_matrix(rows, cols, &m);
  matrix_t mtx = {0};
  s21_create_matrix(cols, rows, &mtx);

  for (int i = 0, c = 1; i < rows; i++)
    for (int j = 0; j < cols; j++) m.matrix[i][j] = c++;

  for (int i = 0, c = 7; i < cols; i++)
    for (int j = 0; j < rows; j++) mtx.matrix[i][j] = c++;

  matrix_t check = {0};
  s21_create_matrix(m.rows, mtx.columns, &check);
  check.matrix[0][0] = 58;
  check.matrix[0][1] = 64;
  check.matrix[1][0] = 139;
  check.matrix[1][1] = 154;

  matrix_t res = {0};
  ck_assert_int_eq(s21_mult_matrix(&m, &mtx, &res), OK);
  ck_assert_int_eq(s21_eq_matrix(&check, &res), SUCCESS);

  s21_remove_matrix(&m);
  s21_remove_matrix(&mtx);
  s21_remove_matrix(&res);
  s21_remove_matrix(&check);
}
END_TEST

START_TEST(test_s21_mult_matrix_1) {
  double count = 1.0;
  double count2 = 3.0;
  matrix_t A;
  matrix_t B;
  matrix_t C;
  matrix_t D;
  s21_create_matrix(1, 3, &A);
  s21_create_matrix(3, 1, &B);
  s21_create_matrix(1, 1, &C);
  for (int i = 0; i < A.rows; i++) {
    for (int j = 0; j < A.columns; j++) {
      A.matrix[i][j] = count;
      B.matrix[j][i] = count2;
      count = count + 1.0;
      count2 = count2 - 1.0;
    }
  }
  for (int i = 0; i < A.rows; i++) {
    for (int j = 0; j < B.columns; j++) {
      for (int k = 0; k < B.rows; k++) {
        C.matrix[i][j] += A.matrix[i][k] * B.matrix[k][j];
      }
    }
  }

  int res = s21_mult_matrix(&A, &B, &D);
  int res_eq = s21_eq_matrix(&C, &D);
  ck_assert_int_eq(res, 0);
  ck_assert_int_eq(res_eq, 1);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&C);
  s21_remove_matrix(&D);
}
END_TEST

// START_TEST(test_s21_mult_matrix_2) {
//   matrix_t A, B, C;
//   s21_create_matrix(1, 3, &A);
//   s21_create_matrix(3, 1, &B);
//   s21_create_matrix(1, 1, &C);

//   int res = s21_mult_matrix(&A, &B, &C);
//   ck_assert_int_eq(res, OK);
//   s21_remove_matrix(&A);
//   s21_remove_matrix(&B);
//   s21_remove_matrix(&C);
// }
// END_TEST

START_TEST(multi_mat_1) {
  matrix_t A;
  int result = s21_mult_matrix(NULL, &A, &A);
  ck_assert_int_eq(result, 1);
}
END_TEST

// START_TEST(multi_mat_2) {
//   matrix_t A;
//   matrix_t B;
//   matrix_t C;
//   s21_create_matrix(10, 10, &A);
//   s21_create_matrix(10, 10, &B);
//   A.rows = 0;
//   int result = s21_mult_matrix(&A, &B, &C);
//   ck_assert_int_eq(result, 1);
//   s21_remove_matrix(&A);
//   s21_remove_matrix(&B);
// }
// END_TEST

// START_TEST(multi_mat_3) {
//   matrix_t A, B, C;
//   s21_create_matrix(2, 3, &A);
//   s21_create_matrix(3, 2, &B);
//   s21_create_matrix(2, 2, &C);

//   int result = s21_mult_matrix(&A, &B, &C);
//   ck_assert_int_eq(result, OK);
//   s21_remove_matrix(&A);
//   s21_remove_matrix(&B);
//   s21_remove_matrix(&C);
// }
// END_TEST

START_TEST(test_s21_mult_number_1) {
  double number = 2.0;
  double count = 1.0;
  matrix_t A;
  matrix_t B;
  matrix_t C;
  s21_create_matrix(3, 3, &A);
  s21_create_matrix(3, 3, &B);
  for (int i = 0; i < A.rows; i++) {
    for (int j = 0; j < A.columns; j++) {
      A.matrix[i][j] = count;
      B.matrix[i][j] = A.matrix[i][j] * number;
      count = count + 1.0;
    }
  }

  int res = s21_mult_number(&A, number, &C);
  int res_eq = s21_eq_matrix(&B, &C);
  ck_assert_int_eq(res, 0);
  ck_assert_int_eq(res_eq, 1);
  s21_remove_matrix(&A);
  s21_remove_matrix(&B);
  s21_remove_matrix(&C);
}
END_TEST

START_TEST(test_mult_number_code_1) {
  matrix_t A = {0}, R_0 = {0};
  s21_create_matrix(0, 0, &A);
  s21_remove_matrix(&A);

  ck_assert_int_eq(s21_mult_number(&A, 2, &R_0), 1);

  matrix_t B = {0}, R_1 = {0};
  s21_create_matrix(-2, -3, &B);
  B.matrix = NULL;

  ck_assert_int_eq(s21_mult_number(&B, 4, &R_1), 1);

  s21_remove_matrix(&B);

  matrix_t R_2 = {0};
  matrix_t *C = NULL;

  ck_assert_int_eq(s21_mult_number(C, 4, &R_2), 1);
}
END_TEST

START_TEST(multi_num_1) {
  matrix_t A;
  int res = s21_mult_number(NULL, 10, &A);
  ck_assert_int_eq(res, 1);
}
END_TEST

// START_TEST(multi_num_2) {
//   matrix_t A;
//   matrix_t C;
//   s21_create_matrix(10, 10, &A);
//   A.rows = 0;
//   int res = s21_mult_number(&A, 10, &C);
//   ck_assert_int_eq(res, 1);
//   s21_remove_matrix(&A);
// }
// END_TEST

START_TEST(test_remove_matrix_code_0) {
  matrix_t A = {0};
  int res_0 = s21_create_matrix(2, 2, &A);
  s21_remove_matrix(&A);
  if (A.matrix != NULL) res_0 = 1;
  ck_assert_int_eq(res_0, 0);

  matrix_t B = {0};
  int res_1 = s21_create_matrix(3, 3, &B);
  s21_remove_matrix(&B);
  if (B.matrix != NULL) res_1 = 1;
  ck_assert_int_eq(res_1, 0);

  matrix_t C = {0};
  int res_2 = s21_create_matrix(4, 4, &C);
  s21_remove_matrix(&C);
  if (C.matrix != NULL) res_2 = 1;
  ck_assert_int_eq(res_2, 0);

  matrix_t D = {0};
  int res_3 = s21_create_matrix(4, 7, &D);
  s21_remove_matrix(&D);
  if (C.matrix != NULL) res_3 = 1;
  ck_assert_int_eq(res_3, 0);

  matrix_t F = {0};
  int res_4 = s21_create_matrix(3, 2, &F);
  s21_remove_matrix(&F);
  if (C.matrix != NULL) res_4 = 1;
  ck_assert_int_eq(res_4, 0);

  matrix_t E = {0};
  int res_5 = s21_create_matrix(3, 2, &E);
  s21_remove_matrix(&E);
  if (C.matrix != NULL) res_5 = 1;
  ck_assert_int_eq(res_5, 0);

  matrix_t *G = NULL;
  // int res_6 = s21_create_matrix(3, 2 , G);
  s21_remove_matrix(G);
  // if(C.matrix != NULL)
  //     res_6 = 1;

  // ck_assert_int_eq(res_6, 0);
}
END_TEST

Suite *test_matrix_suite(void) {
  Suite *suite = suite_create("s21_matrix");

  TCase *test_calc = tcase_create("s21_calc_complements");
  tcase_add_test(test_calc, s21_calc_compl_2);
  tcase_add_test(test_calc, s21_calc_compl_1);
  tcase_add_test(test_calc, complements);
  tcase_add_test(test_calc, empty);
  tcase_add_test(test_calc, size_mismatch);
  tcase_add_test(test_calc, s21_calc_complements_01);
  tcase_add_test(test_calc, s21_calc_complements_02);
  tcase_add_test(test_calc, s21_calc_complements_03);
  tcase_add_test(test_calc, s21_calc_complements_04);
  tcase_add_test(test_calc, complements_1);
  // tcase_add_test(test_calc, complements_2);
  tcase_add_test(test_calc, complements_3);
  suite_add_tcase(suite, test_calc);

  TCase *test_create = tcase_create("s21_create_matrix");
  tcase_add_test(test_create, create_1);
  tcase_add_test(test_create, create_2);
  tcase_add_test(test_create, create_matrix);
  tcase_add_test(test_create, no_rows);
  tcase_add_test(test_create, no_cols);
  tcase_add_test(test_create, test_create_matrix_code_0);
  tcase_add_test(test_create, test_create_matrix_code_1);
  tcase_add_test(test_create, s21_create_matrix_01);
  tcase_add_test(test_create, s21_create_matrix_02);
  tcase_add_test(test_create, s21_create_matrix_03);
  tcase_add_test(test_create, s21_create_matrix_04);
  tcase_add_test(test_create, s21_create_matrix_05);
  tcase_add_test(test_create, s21_create_matrix_06);
  tcase_add_test(test_create, s21_create_matrix_07);
  tcase_add_test(test_create, s21_create_matrix_08);
  tcase_add_test(test_create, s21_create_matrix_09);
  tcase_add_test(test_create, s21_create_matrix_10);

  suite_add_tcase(suite, test_create);

  TCase *test_determinant = tcase_create("s21_determinant");
  tcase_add_test(test_determinant, determinant1);
  tcase_add_test(test_determinant, determinant2);
  tcase_add_test(test_determinant, determinant3);
  tcase_add_test(test_determinant, determinant4);
  tcase_add_test(test_determinant, determinant5);
  tcase_add_test(test_determinant, test_determinant_code_0);
  tcase_add_test(test_determinant, test_determinant_code_1);
  tcase_add_test(test_determinant, test_determinant_code_2);
  tcase_add_test(test_determinant, s21_determinant_01);
  tcase_add_test(test_determinant, s21_determinant_02);
  tcase_add_test(test_determinant, s21_determinant_03);
  tcase_add_test(test_determinant, s21_determinant_04);
  tcase_add_test(test_determinant, s21_determinant_05);
  tcase_add_test(test_determinant, s21_determinant_06);
  suite_add_tcase(suite, test_determinant);

  TCase *test_eq = tcase_create("s21_eq_matrix");
  tcase_add_test(test_eq, test_s21_eq_matrix_1);
  tcase_add_test(test_eq, test_s21_eq_matrix_2);
  tcase_add_test(test_eq, test_s21_eq_matrix_3);
  tcase_add_test(test_eq, test_s21_eq_matrix_4);
  tcase_add_test(test_eq, test_s21_eq_matrix_5);
  // tcase_add_test(test_eq, test_s21_eq_matrix_6);
  tcase_add_test(test_eq, s21_eq_matrix_01);
  tcase_add_test(test_eq, s21_eq_matrix_02);
  tcase_add_test(test_eq, s21_eq_matrix_03);
  tcase_add_test(test_eq, s21_eq_matrix_04);
  tcase_add_test(test_eq, s21_eq_matrix_05);
  tcase_add_test(test_eq, s21_eq_matrix_06);
  tcase_add_test(test_eq, test_eq_matrix_code_1);
  tcase_add_test(test_eq, test_eq_matrix_code_0);
  suite_add_tcase(suite, test_eq);

  TCase *test_inverse = tcase_create("s21_inverse");
  tcase_add_test(test_inverse, test_inverse_matrix_code_0);
  tcase_add_test(test_inverse, test_inverse_matrix_code_1);
  tcase_add_test(test_inverse, test_inverse_matrix_code_2);
  tcase_add_test(test_inverse, inverse);
  tcase_add_test(test_inverse, s21_inverse_1);
  tcase_add_test(test_inverse, s21_inverse_2);
  tcase_add_test(test_inverse, test_normal);
  tcase_add_test(test_inverse, test_not_sqare);
  tcase_add_test(test_inverse, test_zero_det);
  tcase_add_test(test_inverse, test_incorrect);
  tcase_add_test(test_inverse, test_one_by_one);
  tcase_add_test(test_inverse, inverse_1);
  // tcase_add_test(test_inverse, inverse_2);
  tcase_add_test(test_inverse, inverse_3);
  tcase_add_test(test_inverse, inverse_4);
  tcase_add_test(test_inverse, test_s21_inverse_matrix_1);
  tcase_add_test(test_inverse, test_s21_inverse_matrix_2);
  tcase_add_test(test_inverse, test_s21_inverse_matrix_3);
  tcase_add_test(test_inverse, s21_inverse_matrix_01);
  tcase_add_test(test_inverse, s21_inverse_matrix_02);
  tcase_add_test(test_inverse, s21_inverse_matrix_03);
  tcase_add_test(test_inverse, s21_inverse_matrix_04);
  tcase_add_test(test_inverse, s21_inverse_matrix_05);
  tcase_add_test(test_inverse, s21_inverse_matrix_06);

  suite_add_tcase(suite, test_inverse);

  TCase *test_mult_matrix = tcase_create("s21_mult_matrix");
  tcase_add_test(test_mult_matrix, simple_mult);
  tcase_add_test(test_mult_matrix, test_s21_mult_matrix_1);
  // tcase_add_test(test_mult_matrix, test_s21_mult_matrix_2);
  tcase_add_test(test_mult_matrix, multi_mat_1);
  // tcase_add_test(test_mult_matrix, multi_mat_2);
  // tcase_add_test(test_mult_matrix, multi_mat_3);
  tcase_add_test(test_mult_matrix, s21_mult_matrix_01);
  tcase_add_test(test_mult_matrix, s21_mult_matrix_02);
  tcase_add_test(test_mult_matrix, s21_mult_matrix_03);
  tcase_add_test(test_mult_matrix, s21_mult_matrix_04);
  tcase_add_test(test_mult_matrix, s21_mult_matrix_05);
  tcase_add_test(test_mult_matrix, s21_mult_matrix_06);
  tcase_add_test(test_mult_matrix, s21_mult_matrix_07);
  suite_add_tcase(suite, test_mult_matrix);

  TCase *test_mult_number = tcase_create("s21_mult_number");
  tcase_add_test(test_mult_number, test_s21_mult_number_1);
  tcase_add_test(test_mult_number, test_mult_number_code_1);
  tcase_add_test(test_mult_number, multi_num_1);
  // tcase_add_test(test_mult_number, multi_num_2);
  tcase_add_test(test_mult_number, s21_mult_number_01);
  tcase_add_test(test_mult_number, s21_mult_number_02);
  tcase_add_test(test_mult_number, s21_mult_number_03);
  tcase_add_test(test_mult_number, s21_mult_number_04);
  tcase_add_test(test_mult_number, s21_mult_number_05);
  tcase_add_test(test_mult_number, s21_mult_number_06);
  suite_add_tcase(suite, test_mult_number);

  TCase *test_remove = tcase_create("s21_remove");
  tcase_add_test(test_remove, test_remove_matrix_code_0);
  tcase_add_test(test_remove, s21_remove_matrix_01);
  tcase_add_test(test_remove, s21_remove_matrix_02);
  tcase_add_test(test_remove, s21_remove_matrix_03);
  tcase_add_test(test_remove, s21_remove_matrix_04);
  tcase_add_test(test_remove, s21_remove_matrix_05);
  suite_add_tcase(suite, test_remove);

  TCase *test_sum = tcase_create("s21_sum");
  tcase_add_test(test_sum, s21_sum_matrix_01);
  tcase_add_test(test_sum, s21_sum_matrix_02);
  tcase_add_test(test_sum, s21_sum_matrix_03);
  tcase_add_test(test_sum, s21_sum_matrix_04);
  tcase_add_test(test_sum, s21_sum_matrix_05);
  tcase_add_test(test_sum, s21_sum_matrix_06);
  tcase_add_test(test_sum, s21_sum_matrix_07);
  tcase_add_test(test_sum, s21_sum_matrix_08);
  tcase_add_test(test_sum, test_sum_matrix_code_0);
  tcase_add_test(test_sum, test_sum_matrix_code_2);

  suite_add_tcase(suite, test_sum);

  TCase *test_sub = tcase_create("s21_sub");
  tcase_add_test(test_sub, s21_sub_matrix_01);
  tcase_add_test(test_sub, s21_sub_matrix_02);
  tcase_add_test(test_sub, s21_sub_matrix_03);
  tcase_add_test(test_sub, s21_sub_matrix_04);
  tcase_add_test(test_sub, s21_sub_matrix_05);
  tcase_add_test(test_sub, s21_sub_matrix_06);
  tcase_add_test(test_sub, s21_sub_matrix_07);
  tcase_add_test(test_sub, s21_sub_matrix_08);
  tcase_add_test(test_sub, test_sub_matrix_code_0);
  // tcase_add_test(test_sub, test_sub_matrix_code_1);
  tcase_add_test(test_sub, test_sub_matrix_code_2);
  tcase_add_test(test_sub, sub_5);
  // tcase_add_test(test_sub, sub_6);
  tcase_add_test(test_sub, sub_1);
  suite_add_tcase(suite, test_sub);

  TCase *test_transpose = tcase_create("s21_transpose");
  tcase_add_test(test_transpose, s21_transpose_01);
  tcase_add_test(test_transpose, s21_transpose_03);
  tcase_add_test(test_transpose, test_transpose_code_0);

  suite_add_tcase(suite, test_transpose);

  return suite;
}

int main() {
  Suite *suite = test_matrix_suite();
  SRunner *runner = srunner_create(suite);
  srunner_set_fork_status(runner, CK_NOFORK);
  srunner_run_all(runner, CK_NORMAL);
  int failures = srunner_ntests_failed(runner);
  srunner_free(runner);
  return failures == 0 ? 0 : 1;
}