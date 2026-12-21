// Unpenalized subset fits and the iterative bridge GMM estimate (Appendix A).
// R supplies H = X*'X*, c = X*'y*, on the conventional n*gbar'W*gbar scale.
// [[Rcpp::plugins(cpp14)]]
#include <Rcpp.h>
#include <array>
#include <cmath>
#include <algorithm>
using namespace Rcpp;
using Vec = std::array<double,5>;
using Real = long double;

// Cholesky of a principal submatrix with an optional diagonal increment.
static Vec restricted(const NumericMatrix& H, const NumericVector& c,
                      int mask, const Vec& delta) {
    Real L[5][5] = {}, r[5] = {};
    Vec b = {};
    for(int i=0;i<5;i++) if(mask & (1<<i)){
        for(int j=0;j<=i;j++) if(mask & (1<<j)){
            Real a=H(i,j);
            if(i==j) a+=delta[i];
            for(int k=0;k<j;k++) a-=L[i][k]*L[j][k];
            if(i==j && !(a>0)) stop("Nonpositive principal pivot");
            L[i][j]=(i==j)?std::sqrt(a):a/L[j][j];
        }
        Real v=c[i];
        for(int j=0;j<i;j++) v-=L[i][j]*r[j];
        r[i]=v/L[i][i];
    }
    for(int i=4;i>=0;i--) if(mask & (1<<i)){
        Real v=r[i];
        for(int j=i+1;j<5;j++) v-=L[j][i]*b[j];
        b[i]=v/L[i][i];
    }
    return b;
}

// [[Rcpp::export]]
List subset_bridge(NumericMatrix H,NumericVector c,NumericVector iv,
                   NumericVector penalty,NumericVector threshold) {
    int K=penalty.size();
    NumericMatrix B(5,32), P(5,K);
    NumericVector it(K), gap(K);
    for(int k=1;k<32;k++){
        Vec b = {};
        if(k==31) std::copy(iv.begin(),iv.end(),b.begin());
        else b=restricted(H,c,k,Vec{});
        for(int j=0;j<5;j++) B(j,k)=b[j];
    }
    for(int k=0;k<K;k++){
        Vec b = {};
        std::copy(iv.begin(),iv.end(),b.begin());
        int mask=31;
        // Caner (2009) LQA from unrestricted IV with permanent deletions.
        for(int iter=1;iter<=500;iter++){
            Vec d = {};
            for(int j=0;j<5;j++){
                if(std::abs(b[j])<threshold[k]) mask &= ~(1<<j);
                if(mask & (1<<j)) d[j]=penalty[k]/(4*std::pow(std::abs(b[j]),1.5));
            }
            Vec u=restricted(H,c,mask,d);
            double change=0,score=0;
            for(int j=0;j<5;j++){
                if(std::abs(u[j])<threshold[k]) {u[j]=0;mask &= ~(1<<j);}
                change=std::max(change,std::abs(u[j]-b[j]));
            }
            b=u;
            for(int j=0;j<5;j++) if(mask & (1<<j)){
                double s=-2*c[j]+std::copysign(penalty[k]/(2*std::sqrt(std::abs(b[j]))),b[j]);
                for(int l=0;l<5;l++) s+=2*H(j,l)*b[l];
                score=std::max(score,std::abs(s));
            }
            it[k]=iter; gap[k]=score;
            if(!mask || (change<1e-8 && score<1e-4)) break;
            if(iter==500) stop("LQA did not converge for candidate %d",k+1);
        }
        for(int j=0;j<5;j++) P(j,k)=b[j];
    }
    return List::create(_["B"]=B,_["P"]=P,_["iterations"]=it,_["gap"]=gap);
}
