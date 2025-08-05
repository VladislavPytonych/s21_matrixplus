#ifndef __S21MATRIX_H__
#define __S21MATRIX_H__

#include <math.h>

#include <iomanip>
#include <iostream>
#include <limits>
#include <random>

class S21Matrix {
 private:
  int rows_, cols_;
  double **matrix_;

  void CreateMatrix();
  void RemoveMatrix();

 public:
  // constructors
  S21Matrix();
  S21Matrix(const int rows, const int cols);
  S21Matrix(const S21Matrix &other);
  S21Matrix(S21Matrix &&other) noexcept;
  // destructor
  ~S21Matrix();

  // basic methods
  bool EqMatrix(const S21Matrix &other);
  void SumMatrix(const S21Matrix &other);
  void SubMatrix(const S21Matrix &other);
  void MulNumber(const double num);
  void MulMatrix(const S21Matrix &other);
  S21Matrix Transpose();
  S21Matrix CalcComplements();
  double Determinant();
  S21Matrix InverseMatrix();

  // support methods
  void MinorEvl(int p, int q);
  void ReformMtx(int rows, int cols);
  void CpMtx(double **mtx);

  void SetRndMtx();
  void SetOneMtx();
  void SetValMtx(double num);
  void SetZeroMtx();
  void SetArrMtx3x3(double mtx[3][3]);

  void PrntMtx();

  // overloaded operators
  S21Matrix operator+(S21Matrix &other);
  S21Matrix operator-(S21Matrix &other);
  S21Matrix operator*(S21Matrix &other);
  S21Matrix operator*(double num);
  bool operator==(S21Matrix &other);
  S21Matrix &operator=(S21Matrix &other);
  S21Matrix &operator+=(S21Matrix &other);
  S21Matrix &operator-=(S21Matrix &other);
  S21Matrix &operator*=(S21Matrix &other);
  S21Matrix &operator*=(double num);
  double operator()(int i, int j);
};

#endif
