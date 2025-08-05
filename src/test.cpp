#include "gtest/gtest.h"
#include "s21_matrix_oop.h"

TEST(ConstructrorsTest, Constructrors) {
  S21Matrix mtx1(2, 2);
  S21Matrix mtx2(3, 3);
  mtx1 = mtx2;
  EXPECT_EQ(mtx1 == mtx2, 1);

  S21Matrix mtx3(2, 2);
  S21Matrix mtx4(mtx3);
  EXPECT_EQ(mtx3 == mtx4, 1);
}

TEST(EqMtxTest, EqMtx) {
  S21Matrix mtx1(3, 3);
  S21Matrix mtx2(3, 3);
  mtx1.SetOneMtx();
  mtx2.SetOneMtx();
  EXPECT_EQ(mtx1 == mtx2, 1);

  S21Matrix mtx3(3, 3);
  S21Matrix mtx4(3, 3);
  mtx3.SetOneMtx();
  mtx4.SetRndMtx();
  EXPECT_EQ(mtx3 == mtx4, 0);

  S21Matrix mtx5(8, 3);
  S21Matrix mtx6(8, 3);
  mtx5.SetRndMtx();
  mtx6.SetRndMtx();
  EXPECT_EQ(mtx5 == mtx6, 0);

  S21Matrix mtx7(3, 8);
  S21Matrix mtx8(3, 8);
  mtx7.SetRndMtx();
  mtx8.SetRndMtx();
  mtx7 *= 1e-9;
  mtx8 *= 1e-9;
  EXPECT_EQ(mtx7 == mtx8, 1);

  S21Matrix mtx9(3, 5);
  S21Matrix mtx10(3, 8);
  mtx9.SetOneMtx();
  mtx10.SetOneMtx();
  EXPECT_EQ(mtx9 == mtx10, 0);

  S21Matrix mtx11(5, 5);
  S21Matrix mtx12(5, 5);
  mtx11.SetOneMtx();
  mtx12.SetOneMtx();
  int res = mtx11.EqMatrix(mtx12);
  EXPECT_EQ(res, 1);
}

TEST(SumMtxTest, SumMtx) {
  S21Matrix mtx1(3, 3);
  S21Matrix mtx2(3, 3);
  S21Matrix ref(3, 3);
  mtx1.SetOneMtx();
  mtx2.SetOneMtx();
  ref.SetValMtx(2);
  mtx1 += mtx2;
  EXPECT_EQ(ref == mtx1, 1);

  S21Matrix mtx3(3, 8);
  S21Matrix mtx4(3, 8);
  S21Matrix ref2(3, 8);
  mtx3.SetOneMtx();
  mtx4.SetOneMtx();
  ref2.SetValMtx(2);
  mtx3 += mtx4;
  EXPECT_EQ(ref2 == mtx3, 1);

  S21Matrix mtx5(3, 8);
  S21Matrix mtx6(3, 8);
  mtx5.SetOneMtx();
  mtx6.SetOneMtx();

  S21Matrix ref3(mtx5 + mtx6);
  mtx5.SumMatrix(mtx6);
  int res = mtx5.EqMatrix(ref3);

  EXPECT_EQ(res, 1);
}

TEST(SubMtxTest, SubMtx) {
  S21Matrix mtx1(3, 3);
  S21Matrix mtx2(3, 3);
  S21Matrix ref(3, 3);
  mtx1.SetValMtx(2);
  mtx2.SetOneMtx();
  ref.SetOneMtx();
  mtx1 -= mtx2;
  EXPECT_EQ(ref == mtx1, 1);

  S21Matrix mtx3(3, 8);
  S21Matrix mtx4(3, 8);
  S21Matrix ref2(3, 8);
  mtx3.SetValMtx(2);
  mtx4.SetOneMtx();
  ref2.SetOneMtx();
  mtx3 -= mtx4;
  EXPECT_EQ(ref2 == mtx3, 1);

  S21Matrix mtx5(3, 8);
  S21Matrix mtx6(3, 8);
  mtx5.SetOneMtx();
  mtx6.SetOneMtx();

  S21Matrix ref3(mtx5 - mtx6);
  mtx5.SubMatrix(mtx6);
  int res = mtx5.EqMatrix(ref3);

  EXPECT_EQ(res, 1);
}

TEST(MulNumMtxTest, MulNumMtx) {
  S21Matrix mtx1(3, 3);
  S21Matrix ref(3, 3);
  mtx1.SetOneMtx();
  ref.SetValMtx(4);
  mtx1 *= 4;
  EXPECT_EQ(ref == mtx1, 1);

  S21Matrix mtx3(3, 8);
  S21Matrix ref2(3, 8);
  mtx3.SetOneMtx();
  ref2.SetValMtx(5);
  mtx3.MulNumber(5);
  EXPECT_EQ(ref2 == mtx3, 1);
}

TEST(MulMtxTest, MulMtx) {
  S21Matrix mtx1(3, 3);
  S21Matrix mtx2(3, 3);
  S21Matrix ref(3, 3);
  mtx1.SetOneMtx();
  mtx2.SetOneMtx();
  ref.SetValMtx(3);
  mtx1 *= mtx2;
  EXPECT_EQ(ref == mtx1, 1);

  S21Matrix mtx3(1, 5);
  S21Matrix mtx4(5, 1);
  S21Matrix ref2(1, 1);
  mtx3.SetOneMtx();
  mtx4.SetOneMtx();
  ref2.SetValMtx(5);
  mtx3.MulMatrix(mtx4);
  EXPECT_EQ(ref2 == mtx3, 1);

  S21Matrix mtx5(3, 5);
  S21Matrix mtx6(5, 1);
  mtx5.SetOneMtx();
  mtx6.SetOneMtx();

  S21Matrix ref3(mtx5 * mtx6);
  mtx5.MulMatrix(mtx6);
  int res = mtx5.EqMatrix(ref3);

  EXPECT_EQ(res, 1);
}

TEST(TranspMtxTest, TranspMtx) {
  S21Matrix mtx1(3, 3);
  S21Matrix ref(3, 3);

  mtx1.SetOneMtx();

  S21Matrix mtx1_trp = mtx1.Transpose();
  ref.SetOneMtx();
  EXPECT_EQ(ref == mtx1_trp, 1);

  S21Matrix mtx3(2, 5);
  S21Matrix ref2(5, 2);
  ref2.SetOneMtx();
  mtx3.SetOneMtx();
  S21Matrix mtx3_trp = mtx3.Transpose();
  EXPECT_EQ(ref2 == mtx3_trp, 1);

  S21Matrix mtx5(1, 1);
  S21Matrix ref3 = mtx5;
  S21Matrix mtx5_trp = mtx5.Transpose();
  int res = mtx5_trp.EqMatrix(ref3);
  EXPECT_EQ(res, 1);
}

TEST(CalcCmplntsMtxTest, CalcCmplntsMtx) {
  S21Matrix mtx1(3, 3);
  S21Matrix ref(3, 3);
  double input[3][3] = {{1, 2, 3}, {0, 4, 2}, {5, 2, 1}};
  double result[3][3] = {{0, 10, -20}, {4, -14, 8}, {-8, -2, 4}};
  mtx1.SetArrMtx3x3(input);
  ref.SetArrMtx3x3(result);
  S21Matrix mtx1_cmplmnt = mtx1.CalcComplements();

  EXPECT_EQ(mtx1_cmplmnt == ref, 1);
}

TEST(DetMtxTest, DetMtx) {
  S21Matrix mtx1(3, 3);

  double input[3][3] = {{1, 2, 3}, {0, 4, 2}, {5, 2, 1}};
  double result = -40;
  mtx1.SetArrMtx3x3(input);
  double ref = mtx1.Determinant();
  EXPECT_EQ(ref == result, 1);

  S21Matrix mtx2(5, 5);
  mtx2.SetOneMtx();
  double ref2 = mtx2.Determinant();
  EXPECT_EQ(ref2 == 0.0, 1);
}

TEST(InvMtxTest, InvMtx) {
  S21Matrix mtx1(3, 3);
  S21Matrix ref(3, 3);
  double input[3][3] = {{2, 5, 7}, {6, 3, 4}, {5, -2, -3}};
  double result[3][3] = {{1, -1, 1}, {-38, 41, -34}, {27, -29, 24}};
  mtx1.SetArrMtx3x3(input);
  ref.SetArrMtx3x3(result);

  S21Matrix inv_mtx1 = mtx1.InverseMatrix();

  EXPECT_EQ(inv_mtx1 == ref, 1);
}

/****************************************************************
 * In Google Test, no need to write main() function
 * because Google Test provides a default main() function.
 * This default main() function automatically calls RUN_ALL_TESTS()
 *****************************************************************/