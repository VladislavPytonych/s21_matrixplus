#include "s21_matrix_oop.h"

S21Matrix::S21Matrix() {
  rows_ = 0;
  cols_ = 0;
  this->CreateMatrix();
}

S21Matrix::S21Matrix(int rows, int cols) : rows_(rows), cols_(cols) {
  if (rows < 1 || cols < 1)
    abort();
  else
    this->CreateMatrix();
}

S21Matrix::S21Matrix(const S21Matrix& other)
    : rows_(other.rows_), cols_(other.cols_) {
  this->CreateMatrix();
  for (int i = 0; i < rows_; ++i) {
    for (int j = 0; j < cols_; ++j) {
      matrix_[i][j] = other.matrix_[i][j];
    }
  }
}

S21Matrix::S21Matrix(S21Matrix&& other) noexcept
    : rows_(other.rows_), cols_(other.cols_) {
  this->matrix_ = other.matrix_;
  other.matrix_ = nullptr;
}

S21Matrix::~S21Matrix() { this->RemoveMatrix(); }

void S21Matrix::CreateMatrix() {
  matrix_ = new double*[rows_];
  for (int i = 0; i < rows_; ++i) {
    matrix_[i] = new double[cols_]();
  }
}

void S21Matrix::RemoveMatrix() {
  if (this->matrix_ != nullptr) {
    for (int i = 0; i < rows_; ++i) {
      delete[] matrix_[i];
    }
    delete[] matrix_;
    cols_ = 0;
    rows_ = 0;
    matrix_ = nullptr;
  }
}

bool S21Matrix::EqMatrix(const S21Matrix& other) {
  bool res = true;
  double eps = 1e-7;
  if (rows_ != other.rows_ || cols_ != other.cols_) {
    res = false;
  } else {
    for (int i = 0; i < rows_ && res; ++i) {
      for (int j = 0; j < cols_ && res; ++j) {
        if (std::fabs(matrix_[i][j] - other.matrix_[i][j]) >= eps) {
          res = false;
        }
      }
    }
  }
  return res;
}

void S21Matrix::SumMatrix(const S21Matrix& other) {
  if (rows_ != other.rows_ || cols_ != other.cols_) {
    abort();
  }

  for (int i = 0; i < rows_; ++i) {
    for (int j = 0; j < cols_; ++j) {
      matrix_[i][j] += other.matrix_[i][j];
    }
  }
}

void S21Matrix::SubMatrix(const S21Matrix& other) {
  if (rows_ != other.rows_ || cols_ != other.cols_) abort();

  for (int i = 0; i < rows_; ++i) {
    for (int j = 0; j < cols_; ++j) {
      matrix_[i][j] -= other.matrix_[i][j];
    }
  }
}

void S21Matrix::MulNumber(const double num) {
  for (int i = 0; i < rows_; ++i) {
    for (int j = 0; j < cols_; ++j) {
      matrix_[i][j] *= num;
    }
  }
}

void S21Matrix::MulMatrix(const S21Matrix& other) {
  if (cols_ != other.rows_) abort();
  S21Matrix tmp_mtx(rows_, other.cols_);
  tmp_mtx.SetZeroMtx();

  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < other.cols_; j++) {
      for (int k = 0; k < other.rows_; k++) {
        tmp_mtx.matrix_[i][j] += matrix_[i][k] * other.matrix_[k][j];
      }
    }
  }
  ReformMtx(rows_, other.cols_);
  CpMtx(tmp_mtx.matrix_);
}

S21Matrix S21Matrix::Transpose() {
  S21Matrix res_mtx(this->cols_, this->rows_);
  for (int i = 0; i < res_mtx.rows_; ++i) {
    for (int j = 0; j < res_mtx.cols_; ++j) {
      res_mtx.matrix_[i][j] = matrix_[j][i];
    }
  }
  return res_mtx;
}

S21Matrix S21Matrix::CalcComplements() {
  if (rows_ != cols_) abort();

  S21Matrix res_mtx(this->cols_, this->rows_);

  S21Matrix tempmtx(rows_, cols_);
  tempmtx.CpMtx(matrix_);

  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < rows_; j++) {
      double val = 0.0;
      S21Matrix temp_minor(tempmtx);
      int sgn = (int)pow(-1.0, i + j);
      temp_minor.MinorEvl(i, j);
      val = temp_minor.Determinant();
      res_mtx.matrix_[i][j] = val * sgn;
    }
  }
  return res_mtx;
}

double S21Matrix::Determinant() {
  if (rows_ != cols_) abort();

  double res = 0;
  S21Matrix tempmtx(rows_, cols_);
  tempmtx.CpMtx(matrix_);

  int N = tempmtx.rows_;
  if (N == 1)
    res = tempmtx.matrix_[0][0];
  else {
    int sign = 1;
    for (int f = 0; f < N; f++) {
      S21Matrix temp_minor(tempmtx);
      temp_minor.MinorEvl(0, f);
      double tmpdet = temp_minor.Determinant();
      res += sign * matrix_[0][f] * tmpdet;
      sign = -sign;
    }
  }

  return res;
}

S21Matrix S21Matrix::InverseMatrix() {
  double eps = 1e-7;
  double Det = Determinant();
  if (fabs(Det) < eps) abort();

  S21Matrix res_mtx(this->cols_, this->rows_);
  if (rows_ == 1)
    res_mtx.matrix_[0][0] = 1.0 / Det;
  else {
    S21Matrix temp = CalcComplements();
    S21Matrix temp_2 = temp.Transpose();
    res_mtx.CpMtx(temp_2.matrix_);
    res_mtx.MulNumber(1.0 / Det);
  }

  return res_mtx;
}

S21Matrix S21Matrix::operator+(S21Matrix& other) {
  S21Matrix result(*this);
  result.SumMatrix(other);
  return result;
}

S21Matrix S21Matrix::operator-(S21Matrix& other) {
  S21Matrix result(*this);
  result.SubMatrix(other);
  return result;
}

S21Matrix S21Matrix ::operator*(S21Matrix& other) {
  S21Matrix result(*this);
  result.MulMatrix(other);
  return result;
}

S21Matrix S21Matrix::operator*(double num) {
  S21Matrix result(*this);
  result.MulNumber(num);
  return result;
}

bool S21Matrix::operator==(S21Matrix& other) { return EqMatrix(other); }

S21Matrix& S21Matrix::operator=(S21Matrix& other) {
  ReformMtx(other.rows_, other.cols_);
  CpMtx(other.matrix_);
  return *this;
}

S21Matrix& S21Matrix::operator+=(S21Matrix& other) {
  SumMatrix(other);
  return *this;
}

S21Matrix& S21Matrix::operator-=(S21Matrix& other) {
  SubMatrix(other);
  return *this;
}

S21Matrix& S21Matrix::operator*=(S21Matrix& other) {
  MulMatrix(other);
  return *this;
}

S21Matrix& S21Matrix::operator*=(double num) {
  MulNumber(num);
  return *this;
}

double S21Matrix::operator()(int i, int j) {
  if (i < 0 || i > (rows_ - 1) || j < 0 || j > (cols_ - 1)) abort();
  return matrix_[i][j];
}

/*SUPPORT METHODS*/

void S21Matrix::MinorEvl(int p, int q) {
  int i = 0;
  int j = 0;
  int N = rows_;

  if (N > 1) {
    S21Matrix temp_mtx(N - 1, N - 1);
    for (int row = 0; row < N; row++) {
      for (int col = 0; col < N; col++) {
        if (row != p && col != q) {
          temp_mtx.matrix_[i][j++] = matrix_[row][col];
        }
        if (j == N - 1) {
          j = 0;
          i++;
        }
      }
    }
    ReformMtx(N - 1, N - 1);
    CpMtx(temp_mtx.matrix_);
  }
}

void S21Matrix::ReformMtx(int rows, int cols) {
  if (rows < 1 || cols < 1) abort();
  this->RemoveMatrix();
  rows_ = rows;
  cols_ = cols;
  this->CreateMatrix();
  this->SetZeroMtx();
}

void S21Matrix::CpMtx(double** mtx) {
  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < cols_; j++) matrix_[i][j] = mtx[i][j];
  }
}

void S21Matrix::SetRndMtx() {
  std::random_device rd;
  std::mt19937 generator(rd());
  std::uniform_int_distribution<int> distribution(-10, 10);

  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < cols_; j++)
      matrix_[i][j] = (double)distribution(generator);
  }
}

void S21Matrix::SetOneMtx() {
  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < cols_; j++) matrix_[i][j] = 1.0;
  }
}

void S21Matrix::SetValMtx(double num) {
  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < cols_; j++) matrix_[i][j] = num;
  }
}

void S21Matrix::SetZeroMtx() {
  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < cols_; j++) matrix_[i][j] = 0;
  }
}

void S21Matrix::SetArrMtx3x3(double mtx[3][3]) {
  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < cols_; j++) matrix_[i][j] = mtx[i][j];
  }
}

void S21Matrix::PrntMtx() {
  std::cout << "\n";
  for (int i = 0; i < rows_; i++) {
    for (int j = 0; j < cols_; j++) std::cout << matrix_[i][j] << '\t';
    std::cout << "\n";
  }
}
