// Fixed-penalty elastic net: test the KKT conditions on each support and sign.
// [[Rcpp::plugins(cpp14)]]
#include <Rcpp.h>
#include <cmath>
#include <array>
#include <algorithm>
using namespace Rcpp;
using V=std::array<double,5>;
// [[Rcpp::export]]
NumericMatrix tied_solver(NumericMatrix H,NumericVector c,NumericVector lambda,int n,
                          NumericVector gamma){
  // For each common penalty, the output columns hold the adaptive fit
  // (1-5), the preliminary fit (6-10), and scaled KKT residuals (11-12).
  NumericMatrix result(lambda.size()*gamma.size(),12);
  double scale=1;
  for(int j=0;j<5;++j)scale=std::max(scale,1+std::abs(c[j]));
  for(int l=0;l<lambda.size();++l){
    double rho=lambda[l]/n,ell=rho/2,fac=1+rho;
    // I[mask] contains the inverse on each candidate active set,
    // formed by a block inversion and padded with zeros.
    double A[5][5],I[32][5][5]={};
    for(int j=0;j<5;++j)for(int k=0;k<5;++k)
      A[j][k]=H(j,k)+(j==k?rho:0.);
    for(int k=0;k<5;++k)for(int mask=0;mask<(1<<k);++mask){
      int ext=mask+(1<<k);
      V u={};double denom=A[k][k];
      for(int j=0;j<k;++j){
        for(int q=0;q<k;++q)u[j]+=I[mask][j][q]*A[q][k];
        denom-=u[j]*A[k][j];
      }
      if(!(denom>0))stop("Nonpositive Schur complement");
      I[ext][k][k]=1/denom;
      for(int j=0;j<k;++j){
        I[ext][j][k]=I[ext][k][j]=-u[j]/denom;
        for(int q=0;q<k;++q)I[ext][j][q]=I[mask][j][q]+u[j]*u[q]/denom;
      }
    }
    auto solve=[&](const V &w, double &err) {
      int allowed=0;
      for(int j=0;j<5;++j)if(std::isfinite(w[j]))allowed|=(1<<j);
      V best={};err=R_PosInf;
      // Base-three digits represent negative, inactive, or positive.
      for(int code=0;code<243;++code){
        int h=code,mask=0;V b={},s={},rhs={};
        for(int j=0;j<5;++j){s[j]=h%3-1;h/=3;if(s[j])mask|=1<<j;}
        if(mask&~allowed)continue;
        for(int j=0;j<5;++j)if(s[j])rhs[j]=c[j]-s[j]*ell*w[j];
        bool ok=true;
        for(int j=0;j<5;++j)if(s[j]){
          for(int k=0;k<5;++k)b[j]+=I[mask][j][k]*rhs[k];
          if(b[j]*s[j]<=0){ok=false;break;}
          if(std::abs(b[j])<1e-9)b[j]=0;
        }
        if(!ok)continue;
        double gap=0;
        for(int j=0;j<5;++j)if(allowed&(1<<j)){
          double res=c[j];
          for(int k=0;k<5;++k)res-=A[j][k]*b[k];
          gap=std::max(gap,b[j]==0?std::abs(res)-ell*w[j]:
                       std::abs(res-ell*w[j]*s[j]));
        }
        if(gap/scale<err){err=gap/scale;best=b;}
        if(err<1e-13)break;
      }
      if(err>1e-7)stop("No verified KKT solution");
      for(auto &v:best)v*=fac;
      return best;
    };
    V w={{1,1,1,1,1}};double e0=0,e=0;
    V pre=solve(w,e0);
    for(int k=0;k<gamma.size();++k){
      int row=k*lambda.size()+l;
      for(int j=0;j<5;++j)w[j]=(std::abs(pre[j])>1e-9)?std::pow(std::abs(pre[j]),-gamma[k]):R_PosInf;
      V b=solve(w,e);
      for(int j=0;j<5;++j){result(row,j)=b[j];result(row,j+5)=pre[j];}
      result(row,10)=e0;result(row,11)=e;
    }
  }
  return result;
}
