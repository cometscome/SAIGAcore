#include "saiga/linalg.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace saiga::linalg {
namespace {
void require(bool ok,const char*why){if(!ok)throw std::invalid_argument(why);}
std::size_t extent(int m,int n){
  require(m>0&&n>0,"positive matrix extents required");
  require(std::size_t(m)<=std::numeric_limits<std::size_t>::max()/std::size_t(n)/sizeof(Complex),"matrix size overflow");
  return std::size_t(m)*n;
}
void finite(View a){auto n=extent(a.rows,a.cols);require(a.data,"null matrix data");
  for(std::size_t i=0;i<n;++i)require(std::isfinite(a.data[i].real())&&std::isfinite(a.data[i].imag()),"nonfinite matrix");}
void same(View a,View b){require(a.rows==b.rows&&a.cols==b.cols,"matrix shape mismatch");}
Complex at(View a,int i,int j){return a.data[i+std::size_t(a.rows)*j];}
void policy(Domain d){require(std::isfinite(d.rank_rtol)&&d.rank_rtol>0&&d.rank_rtol<1&&
  std::isfinite(d.gap_rtol)&&d.gap_rtol>0&&d.gap_rtol<1&&
  std::isfinite(d.orthogonality_tol)&&d.orthogonality_tol>0&&d.orthogonality_tol<1,"invalid domain policy");}
void orthogonal(View q,double tol){
  require(q.rows>=q.cols,"thin factor shape");
  for(int i=0;i<q.cols;++i)for(int j=0;j<q.cols;++j){Complex z{};
    for(int k=0;k<q.rows;++k)z+=std::conj(at(q,k,i))*at(q,k,j);
    require(std::abs(z-Complex(i==j))<=tol,"factor columns must be orthonormal");}
}
Matrix subtract(View a,View b){same(a,b);Matrix c(a.rows,a.cols);for(std::size_t i=0;i<c.data.size();++i)c.data[i]=a.data[i]-b.data[i];return c;}
}
Matrix::Matrix(int m,int n):rows(m),cols(n),data(extent(m,n)){}
Matrix adjoint(View a){finite(a);Matrix b(a.cols,a.rows);for(int i=0;i<a.rows;++i)for(int j=0;j<a.cols;++j)b(j,i)=std::conj(at(a,i,j));return b;}
Matrix product(View a,View b){finite(a);finite(b);require(a.cols==b.rows,"product inner extent");Matrix c(a.rows,b.cols);
  for(int j=0;j<b.cols;++j)for(int k=0;k<a.cols;++k)for(int i=0;i<a.rows;++i)c(i,j)+=at(a,i,k)*at(b,k,j);
  finite(c);return c;}
Matrix matmul_jvp(View a,View da,View b,View db){same(a,da);same(b,db);auto c=product(da,b),d=product(a,db);
  for(std::size_t i=0;i<c.data.size();++i)c.data[i]+=d.data[i];
  finite(c);return c;}
Matrix qr_q_jvp(View q,View r,View da,Domain d){
  policy(d);finite(q);finite(r);finite(da);same(q,da);
  require(r.rows==q.cols&&r.cols==q.cols,"QR factor shape");orthogonal(q,d.orthogonality_tol);
  double scale=0;for(int j=0;j<r.cols;++j)for(int i=0;i<r.rows;++i)scale=std::max(scale,std::abs(at(r,i,j)));
  require(std::isfinite(scale)&&scale>0,"QR rank deficiency");
  for(int j=0;j<r.cols;++j){require(std::abs(at(r,j,j))/scale>d.rank_rtol,"QR rank deficiency");
    require(std::abs(at(r,j,j).imag())/scale<=d.orthogonality_tol,"QR requires real diagonal gauge");
    for(int i=j+1;i<r.rows;++i)require(std::abs(at(r,i,j))/scale<=d.orthogonality_tol,"R must be upper triangular");}
  Matrix m(da.rows,da.cols);std::copy(da.data,da.data+m.data.size(),m.data.begin());
  for(int j=0;j<m.cols;++j)for(int i=0;i<m.rows;++i){for(int k=0;k<j;++k)m(i,j)-=m(i,k)*at(r,k,j);m(i,j)/=at(r,j,j);}
  auto h=product(adjoint(q),m);Matrix omega(q.cols,q.cols);
  for(int j=0;j<q.cols;++j){omega(j,j)=Complex(0,h(j,j).imag());
    for(int i=j+1;i<q.cols;++i){omega(i,j)=h(i,j);omega(j,i)=-std::conj(h(i,j));}}
  auto correction=product(q,subtract(omega,h));for(std::size_t i=0;i<m.data.size();++i)m.data[i]+=correction.data[i];
  finite(m);return m;
}
SvdTangent svd_jvp(View u,const std::vector<double>&s,View vh,View da,Domain d){
  policy(d);finite(u);finite(vh);finite(da);int r=std::min(da.rows,da.cols);
  require(u.rows==da.rows&&u.cols==r&&vh.rows==r&&vh.cols==da.cols&&s.size()==std::size_t(r),"thin SVD factor shape");
  auto v=adjoint(vh);orthogonal(u,d.orthogonality_tol);orthogonal(v,d.orthogonality_tol);
  require(std::isfinite(s[0])&&s[0]>0,"SVD positive spectrum required");
  for(int i=0;i<r;++i){require(std::isfinite(s[i])&&s[i]/s[0]>d.rank_rtol,"SVD positive spectrum required");
    if(i)require(s[i]<=s[i-1],"SVD values must be descending");
    for(int j=0;j<i;++j)require(std::abs(std::pow(s[i]/s[0],2)-std::pow(s[j]/s[0],2))>d.gap_rtol,"SVD simple separated spectrum required");}
  auto dv=product(da,v),h=product(adjoint(u),dv);Matrix ou(r,r),ov(r,r);std::vector<double>ds(r);
  for(int i=0;i<r;++i){ds[i]=h(i,i).real();ou(i,i)=Complex(0,h(i,i).imag()/s[i]);
    for(int j=0;j<r;++j)if(i!=j){double si=s[i]/s[0],sj=s[j]/s[0],den=sj*sj-si*si;
      ou(i,j)=(sj*h(i,j)+si*std::conj(h(j,i)))/den/s[0];
      ov(i,j)=(si*h(i,j)+sj*std::conj(h(j,i)))/den/s[0];}}
  auto du=product(u,ou),dvv=product(v,ov);
  auto uc=subtract(dv,product(u,h)),vc=subtract(product(adjoint(da),u),product(v,adjoint(h)));
  for(int j=0;j<r;++j){for(int i=0;i<u.rows;++i)du(i,j)+=uc(i,j)/s[j];for(int i=0;i<v.rows;++i)dvv(i,j)+=vc(i,j)/s[j];}
  finite(du);finite(dvv);return {std::move(du),std::move(ds),adjoint(dvv)};
}
std::vector<Complex> bilinear_jvp(const Bilinear&apply,std::size_t n,const Complex*a,const Complex*da,const Complex*b,const Complex*db){
  require(bool(apply)&&n>0&&a&&da&&b&&db,"bilinear callback/buffer/extent required");
  std::vector<Complex>x(n),y(n);apply(da,b,x.data());apply(a,db,y.data());
  for(std::size_t i=0;i<n;++i){x[i]+=y[i];require(std::isfinite(x[i].real())&&std::isfinite(x[i].imag()),"nonfinite bilinear tangent");}return x;
}
ProductCotangent matmul_vjp(View a,View b,View gc){
  require(a.cols==b.rows&&gc.rows==a.rows&&gc.cols==b.cols,"product cotangent shape");
  return {product(gc,adjoint(b)),product(adjoint(a),gc)};
}
Matrix qr_q_vjp(View q,View r,View gq,Domain d){
  same(q,gq);finite(gq);Matrix zero(q.rows,q.cols);qr_q_jvp(q,r,zero,d);
  auto go=product(adjoint(q),gq);Matrix gh(q.cols,q.cols);
  for(int j=0;j<q.cols;++j)for(int i=0;i<q.cols;++i)gh(i,j)=-go(i,j);
  for(int j=0;j<q.cols;++j){gh(j,j)+=Complex(0,go(j,j).imag());
    for(int i=j+1;i<q.cols;++i)gh(i,j)+=go(i,j)-std::conj(go(j,i));}
  auto gm=product(q,gh);for(std::size_t i=0;i<gm.data.size();++i)gm.data[i]+=gq.data[i];
  // Right solve with R^H, a lower-triangular matrix.
  for(int j=q.cols-1;j>=0;--j)for(int i=0;i<q.rows;++i){
    for(int k=j+1;k<q.cols;++k)gm(i,j)-=gm(i,k)*std::conj(at(r,j,k));
    gm(i,j)/=std::conj(at(r,j,j));}
  finite(gm);return gm;
}
Matrix svd_vjp(View u,const std::vector<double>&s,View vh,View gu,const std::vector<double>&gs,View gvh,Domain d){
  same(u,gu);same(vh,gvh);finite(gu);finite(gvh);require(gs.size()==s.size(),"singular-value cotangent shape");
  for(auto x:gs)require(std::isfinite(x),"nonfinite singular-value cotangent");
  Matrix zero(u.rows,vh.cols);svd_jvp(u,s,vh,zero,d);int r=u.cols;
  auto v=adjoint(vh),gv=adjoint(gvh),guu=product(adjoint(u),gu),gvv=product(adjoint(v),gv);
  double scale=1;for(auto z:guu.data)scale=std::max(scale,std::abs(z));for(auto z:gvv.data)scale=std::max(scale,std::abs(z));
  for(int i=0;i<r;++i)require(std::abs((guu(i,i)+gvv(i,i)).imag())<=d.orthogonality_tol*scale,"SVD cotangent depends on factor phase");
  Matrix zu(gu.rows,r),zv(gv.rows,r),gh(r,r);
  for(int j=0;j<r;++j){for(int i=0;i<gu.rows;++i)zu(i,j)=at(gu,i,j)/s[j];for(int i=0;i<gv.rows;++i)zv(i,j)=gv(i,j)/s[j];}
  auto ga=product(zu,vh),other=product(u,adjoint(zv));
  for(std::size_t i=0;i<ga.data.size();++i)ga.data[i]+=other.data[i];
  auto hu=product(adjoint(u),zu),hv=product(adjoint(zv),v);
  for(int j=0;j<r;++j)for(int i=0;i<r;++i)gh(i,j)=-hu(i,j)-hv(i,j);
  for(int i=0;i<r;++i){gh(i,i)+=Complex(gs[i],guu(i,i).imag()/s[i]);
    for(int j=0;j<r;++j)if(i!=j){double si=s[i]/s[0],sj=s[j]/s[0],den=sj*sj-si*si;
      gh(i,j)+=(sj*guu(i,j)+si*gvv(i,j))/den/s[0];
      gh(j,i)+=std::conj((si*guu(i,j)+sj*gvv(i,j))/den/s[0]);}}
  auto coupled=product(product(u,gh),vh);for(std::size_t i=0;i<ga.data.size();++i)ga.data[i]+=coupled.data[i];
  finite(ga);return ga;
}
}
