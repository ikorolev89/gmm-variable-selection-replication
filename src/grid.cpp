// Online Appendix B.2: adaptive elastic net over the six main grids and
// four additional endpoint restrictions. The grids share candidate estimates.
// [[Rcpp::plugins(cpp14)]]
#include <Rcpp.h>
#include <array>
#include <cmath>
#include <cstdint>
#include <algorithm>
using namespace Rcpp;
namespace {
using V=std::array<double,5>;
using M=std::array<V,5>;
constexpr double eps=1e-9;
struct Solver {
  M A, inv[32]={};
  V h, ridge;
  double norm=1, kkt=0;
  int fallback=0;
  // Invert the 31 principal submatrices once per ridge penalty.
  Solver(const M& H, const V& g, double rho): A(H),h(g) {
    for(int i=0;i<5;i++){A[i][i]+=rho; norm=std::max(norm,1+std::abs(h[i]));}
    for(int i=0;i<5;i++) for(int m=0;m<(1<<i);m++){
      int next=m|(1<<i);
      V u={};
      double d=A[i][i];
      for(int j=0;j<i;j++){
        for(int q=0;q<i;q++) u[j]+=inv[m][j][q]*A[q][i];
        d-=u[j]*A[i][j];
      }
      if(!(d>0)) stop("Nonpositive pivot");
      inv[next][i][i]=1/d;
      for(int j=0;j<i;j++){
        inv[next][i][j]=inv[next][j][i]=-u[j]/d;
        for(int q=0;q<i;q++)inv[next][j][q]=inv[m][j][q]+u[j]*u[q]/d;
      }
    }
    ridge=fit(31,h);
  }
  V fit(int m,const V &rhs) const {
    V b={};
    for(int j=0;j<5;j++) if(m&(1<<j))
      for(int k=0;k<5;k++) if(m&(1<<k)) b[j]+=inv[m][j][k]*rhs[k];
    return b;
  }
  // Short active-set search. A candidate must satisfy *all* KKT conditions.
  // Enumerate all support/sign combinations if the guesses do not converge.
  V solve(const V& w, double l, double fac) {
    V sign={},p={},b={};
    for(int j=0;j<5;j++){
      p[j]=l*w[j];
      if(std::abs(ridge[j])>p[j]*inv[31][j][j]) sign[j]=ridge[j]>0?1:-1;
    }
    for(int step=-6;step<243;step++){
      if(step>=0){
        if(step==0) ++fallback;
        int z=step;
        for(int j=0;j<5;j++){sign[j]=z%3-1;z/=3;}
      }
      int m=0;V rhs={};bool bad=false;
      for(int j=0;j<5;j++) if(sign[j]){
        if(!std::isfinite(p[j])) {bad=true; break;}
        rhs[j]=h[j]-sign[j]*p[j]; m|=1<<j;
      }
      if(bad)continue;
      b=fit(m,rhs);
      for(int j=0;j<5;j++) if(sign[j] && b[j]*sign[j]<=0){sign[j]=0;bad=true;}
      if(bad)continue;
      double gap=0;
      for(int j=0;j<5;j++){
        double v=h[j];
        for(int k=0;k<5;k++)v-=A[j][k]*b[k];
        if(sign[j]) gap=std::max(gap,std::abs(v-p[j]*sign[j]));
        else if(std::abs(v)>p[j]){
          gap=std::max(gap,std::abs(v)-p[j]); sign[j]=v>0?1:-1;
        }
      }
      if(gap>norm*1e-12)continue;
      for(double &v:b)if(std::abs(v)<eps)v=0;
      // Repeat after applying the original solver's numerical-zero convention.
      for(int j=0;j<5;j++){
        double v=h[j];
        for(int k=0;k<5;k++)v-=A[j][k]*b[k];
        double r=b[j]==0? std::abs(v)-p[j]:std::abs(v-std::copysign(p[j],b[j]));
        gap=std::max(gap,r);
      }
      kkt=std::max(kkt,gap/norm);
      if(!(kkt<1e-7))stop("KKT residual exceeds tolerance");
      for(double &v:b)v*=fac;
      return b;
    }
    stop("No solution found");
  }
};
struct Result {
  V b={};
  int mask=-1, hits=0, count=0, rawmask=-1;
  uint32_t visited=0;
  double best=R_PosInf, bestTrue=R_PosInf, rawbest=R_PosInf, one=0,star=0,two=0;
  void add(const V &x, double a, double s, double r, int m, double score, double raw) {
    count++; visited|=(uint32_t(1)<<m);
    if(m==21){hits++;bestTrue=std::min(bestTrue,score);}
    if(score<best){best=score;b=x;one=a;star=s;two=r;mask=m;}
    if(raw<rawbest){rawbest=raw;rawmask=m;}
  }
};
}
// One draw. Bit j of a mask represents regressor j+1, so the true mask is 21.
// [[Rcpp::export]]
NumericMatrix evaluate_grids(NumericMatrix X, NumericVector y, NumericMatrix H, NumericVector h,
                             NumericVector full, NumericVector lambda, int n) {
  if (X.nrow()!=6 || X.ncol()!=5 || y.size()!=6 || H.nrow()!=5 ||
      H.ncol()!=5 || h.size()!=5 || full.size()!=5 || lambda.size()!=13 || n<=0)
    stop("Unexpected grid solver inputs");
  M gram; V g,unit={{1,1,1,1,1}};
  double x[6][5],v[6];
  for(int i=0;i<6;i++){
    v[i]=y[i]; for(int j=0;j<5;j++)x[i][j]=X(i,j);
  }
  for(int j=0;j<5;j++){g[j]=h[j];for(int k=0;k<5;k++)gram[j][k]=H(j,k);}
  Result z[10]; double kkt=0, logn=std::log(n); int fallbacks=0;
  // Index i corresponds to 10^(i-10). The smallest grid uses indices 4,10,11.
  // The middle grid uses 4 to 11, and the largest uses all 13 values.
  int tier[13];
  for(int j=0;j<13;j++)tier[j]=(j==4||j==10||j==11)?0:((j>=4&&j<=11)?1:2);
  // Strict improvement only: ties favor the smaller ridge penalty (r), then
  // the preliminary Lasso penalty (a), then the adaptive Lasso penalty (t).
  for(int r=0;r<13;r++){
    double rho=lambda[r]/n, fac=1+rho;
    Solver s(gram,g,rho);
    for(int a=0;a<13;a++){
      V pre=s.solve(unit,lambda[a]/(2*n),fac),w;
      for(int j=0;j<5;j++) w[j]=std::abs(pre[j])>eps?std::pow(std::abs(pre[j]),-4.5):R_PosInf;
      for(int t=0;t<13;t++){
        V b=s.solve(w,lambda[t]/(2*n),fac),d;
        int m=0,k=0;
        for(int j=0;j<5;j++){
          if(std::abs(b[j])>eps){m|=(1<<j);++k;}
          d[j]=b[j]-full[j];
        }
        // Evaluate Q + k log(n) both relative to unrestricted GMM and directly.
        // The restricted fit's excess Q is ||X (b - full)||^2 by projection.
        double excess=0,Q=0;
        for(int i=0;i<6;i++){
          double e=0,u=v[i];
          for(int j=0;j<5;j++){e+=x[i][j]*d[j];u-=x[i][j]*b[j];}
          excess+=e*e;Q+=u*u;
        }
        double score=excess+(k-5)*logn, raw=Q+k*logn;
        if(!std::isfinite(score)||!std::isfinite(raw))stop("Nonfinite score");
        for(int group=std::max({tier[a],tier[t],tier[r]});group<3;group++){
          z[2*group+1].add(b,lambda[a],lambda[t],lambda[r],m,score,raw);
          if(a==t&&t==r)z[2*group].add(b,lambda[a],lambda[t],lambda[r],m,score,raw);
        }
        // Extra restrictions in order: lower minimum only, higher maximum
        // only, exclude 100 at both Lasso stages, exclude 100 at ridge stage.
        bool admit[4]={std::max({a,t,r})<=11, std::min({a,t,r})>=4,
                       a<=11 && t<=11, r<=11};
        for(int j=0;j<4;j++)
          if(admit[j])z[6+j].add(b,lambda[a],lambda[t],lambda[r],m,score,raw);
      }
    }
    kkt=std::max(kkt,s.kkt); fallbacks+=s.fallback;
  }
  NumericMatrix out(10,17);
  for(int j=0;j<10;j++){
    const Result &s=z[j];
    for(int l=0;l<5;l++)out(j,l)=s.b[l];
    out(j,5)=s.one;out(j,6)=s.star;out(j,7)=s.two;
    out(j,8)=s.mask;out(j,9)=s.hits;out(j,10)=s.best;
    out(j,11)=s.visited;out(j,12)=s.bestTrue;out(j,13)=s.count;
    out(j,14)=s.rawmask;out(j,15)=kkt;out(j,16)=fallbacks;
  }
  return out;
}
