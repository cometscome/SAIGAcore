#pragma once
#include <complex>
#include <functional>
#include <vector>

namespace saiga::linalg {
using Complex=std::complex<double>;
struct View { const Complex* data; int rows,cols; };
struct Matrix {
  int rows,cols;
  std::vector<Complex> data;
  Matrix(int rows,int cols);
  operator View() const { return {data.data(),rows,cols}; }
  Complex& operator()(int i,int j){return data[i+std::size_t(rows)*j];}
  Complex operator()(int i,int j)const{return data[i+std::size_t(rows)*j];}
};
struct Domain {
  double rank_rtol=1e-10;
  double gap_rtol=1e-9;
  double orthogonality_tol=1e-8;
};
struct SvdTangent { Matrix u; std::vector<double> s; Matrix vh; };
// Read-only compact column-major views. Results own their memory.
Matrix product(View a,View b);
Matrix adjoint(View a);
Matrix matmul_jvp(View a,View da,View b,View db);
Matrix qr_q_jvp(View q,View r,View da,Domain domain={});
SvdTangent svd_jvp(View u,const std::vector<double>&s,View vh,View da,Domain domain={});
struct ProductCotangent { Matrix a,b; };
ProductCotangent matmul_vjp(View a,View b,View gc);
Matrix qr_q_vjp(View q,View r,View gq,Domain domain={});
// SVD cotangents must annihilate the common column-phase gauge.
Matrix svd_vjp(View u,const std::vector<double>&s,View vh,View gu,
  const std::vector<double>&gs,View gvh,Domain domain={});
// The callback owns the axis/layout semantics; its output must overwrite all n entries.
// No implicit conjugation: conjugate inputs explicitly outside this bilinear map.
using Bilinear=std::function<void(const Complex*,const Complex*,Complex*)>;
std::vector<Complex> bilinear_jvp(const Bilinear&apply,std::size_t n,
  const Complex*a,const Complex*da,const Complex*b,const Complex*db);
}
