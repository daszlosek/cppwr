// cppwr: C++ power calculations for the pwr package, via Boost.Math.
// No R:: distribution calls, no callbacks into R. Boost comes from LinkingTo: BH.
// Boost.Math needs C++14 or later, which is the default from R 4.1.

// Boost otherwise does double calculations in 80-bit long double, which is two to
// three times slower here and no closer to pwr. Must come before any Boost header.
#define BOOST_MATH_PROMOTE_DOUBLE_POLICY false

#include <Rcpp.h>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#include <functional>
#include <initializer_list>

#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <boost/math/distributions/non_central_t.hpp>
#include <boost/math/distributions/fisher_f.hpp>
#include <boost/math/distributions/non_central_f.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/non_central_chi_squared.hpp>
#include <boost/math/tools/roots.hpp>

using namespace Rcpp;
using namespace boost::math;

// ---------------------------------------------------------------------------
// shared helpers
// ---------------------------------------------------------------------------
// Standard normal tails. Boost's cdf() is this same erfc plus argument checks; NaN
// still goes through cdf() so that it raises the same error.
static inline double up(double x){
  return ISNAN(x) ? cdf(complement(normal(0,1), x)) : 0.5*std::erfc(x*M_SQRT1_2);
}
static inline double lo(double x){ return up(-x); }

// Remembers recent critical values. Scenarios in a grid, and the steps of a root
// search, mostly share the same sig.level and degrees of freedom, and quantiles cost
// as much as the power itself. Keys must match exactly, so results do not change.
template<int BITS> class Memo {
  struct Entry { double a, b, c, value; };
  Entry tab[1<<BITS];
  static std::uint64_t bits(double x){ std::uint64_t u; std::memcpy(&u,&x,sizeof u); return u; }
public:
  Memo(){ for(Entry& e : tab) e.a=std::numeric_limits<double>::quiet_NaN(); }  // never matches
  template<class F> double get(double a,double b,double c,F f){
    std::uint64_t h=bits(a)*0x9E3779B97F4A7C15ULL;
    h=(h^(h>>32)^bits(b))*0xBF58476D1CE4E5B9ULL;
    h=(h^(h>>32)^bits(c))*0x94D049BB133111EBULL;
    Entry& e=tab[h>>(64-BITS)];
    if(!(e.a==a && e.b==b && e.c==c)){ double v=f(); e.a=a; e.b=b; e.c=c; e.value=v; }
    return e.value;
  }
};
// upper-tail critical values
static double zq(double a){
  static Memo<4> m;
  return m.get(a,0,0,[&]{ return quantile(complement(normal(0,1),a)); });
}
static double tq(double nu,double a){
  static Memo<10> m;
  return m.get(nu,a,0,[&]{ return quantile(complement(students_t(nu),a)); });
}
static double chiq(double df,double a){
  static Memo<8> m;
  return m.get(df,a,0,[&]{ return quantile(complement(chi_squared(df),a)); });
}
static double fq(double d1,double d2,double a){
  static Memo<12> m;
  return m.get(d1,d2,a,[&]{ return quantile(complement(fisher_f(d1,d2),a)); });
}
static inline int tside_of(const std::string& a){
  if(a=="less") return 1;
  if(a=="two.sided") return 2;
  if(a=="greater") return 3;
  Rcpp::stop("alternative must be \"two.sided\", \"less\", or \"greater\"");
}
static inline int tsample_of(const std::string& a){
  if(a=="two.sample") return 2;
  if(a=="one.sample" || a=="paired") return 1;
  Rcpp::stop("type must be \"two.sample\", \"one.sample\", or \"paired\"");
}
static inline void same_len(R_xlen_t a, R_xlen_t b, const char* args){
  if(a!=b) Rcpp::stop("%s must have the same length", args);
}

static inline bool any_nan(std::initializer_list<double> v){
  for(double x : v) if(ISNAN(x)) return true;
  return false;
}
// sig.level in a grid: one value for every row, or one per row
static inline void sig_len(const NumericVector& sig, R_xlen_t N){
  if(sig.size()!=1 && sig.size()!=N)
    Rcpp::stop("sig.level must have length 1 or the same length as the other inputs");
}
static inline double sig_at(const NumericVector& sig, R_xlen_t i){
  return sig.size()==1 ? sig[0] : sig[i];
}

// bracketed root of pf(x) - tgt via TOMS-748, with outward bracket expansion
static double root(std::function<double(double)> pf, double tgt,
                   double lo_, double hi_, double lob, double hib){
  auto f=[&](double x){ return pf(x)-tgt; };
  double flo=f(lo_), fhi=f(hi_); int g=0;
  while(flo*fhi>0.0 && g++<100){
    double s=hi_-lo_;
    if(lo_>lob){ lo_=std::max(lob,lo_-s); flo=f(lo_); }
    if(hi_<hib){ hi_=std::min(hib,hi_+s); fhi=f(hi_); }
    if(lo_<=lob && hi_>=hib) break;
  }
  if(flo*fhi>0.0) Rcpp::stop("could not bracket a root (target not achievable in range)");
  tools::eps_tolerance<double> et(45); boost::uintmax_t it=200;
  auto pr=tools::toms748_solve(f, lo_, hi_, flo, fhi, et, it);
  return 0.5*(pr.first+pr.second);
}

// bracket constants
static const double NLO=2+1e-10, NHI=1e9;      // sample size
static const double ELO=1e-10,   EHI=1e7;      // effect size
static const double SLO=1e-10,   SHI=1-1e-10;  // sig.level / correlation

// Root in an effect size (h or d). Two-sided power depends only on |effect|, so
// search positive values. One-sided power is monotone over the whole real line:
// flip "less" so power increases in x, then search the side of zero holding the
// target (power at zero effect is sig.level, so targets below it lie past zero).
static double root_es(std::function<double(double)> pf, double tgt, int t){
  if(t==2) return root(pf,tgt,ELO,EHI,ELO,20);
  double s=(t==1)?-1.0:1.0;
  auto g=[&](double x){ return pf(s*x); };
  if(g(ELO)<=tgt) return s*root(g,tgt,ELO,EHI,ELO,EHI);
  return s*root(g,tgt,-10,0.01,-EHI,0.01);
}

// ---------------------------------------------------------------------------
// scalar power cores
// ---------------------------------------------------------------------------
static double pw_2p(double h,double n,double sig,int t){
  if(sig==0.0 || sig==1.0) return sig;
  double he=(t==2?std::fabs(h):h), d=he*std::sqrt(n)/std::sqrt(2.0);
  if(t==2){double q=zq(sig/2); return up(q-d)+lo(-q-d);}
  if(t==3){double q=zq(sig);   return up(q-d);}
  double q=zq(sig); return lo(-q-d);
}
static double pw_2p2n(double h,double n1,double n2,double sig,int t){
  if(sig==0.0 || sig==1.0) return sig;
  double he=(t==2?std::fabs(h):h), d=he*std::sqrt(n1*n2/(n1+n2));
  if(t==2){double q=zq(sig/2); return up(q-d)+lo(-q-d);}
  if(t==3){double q=zq(sig);   return up(q-d);}
  double q=zq(sig); return lo(-q-d);
}
static double pw_p(double h,double n,double sig,int t){
  if(sig==0.0 || sig==1.0) return sig;
  double he=(t==2?std::fabs(h):h), d=he*std::sqrt(n);
  if(t==2){double q=zq(sig/2); return up(q-d)+lo(-q-d);}
  if(t==3){double q=zq(sig);   return up(q-d);}
  double q=zq(sig); return lo(-q-d);
}
static double pw_norm(double de,double n,double sig,int t){
  if(sig==0.0 || sig==1.0) return sig;
  double he=(t==2?std::fabs(de):de), d=he*std::sqrt(n);
  if(t==2){double q=zq(sig/2); return up(q-d)+lo(-q-d);}
  if(t==3){double q=zq(sig);   return up(q-d);}
  double q=zq(sig); return lo(-q-d);
}
static double pw_r(double n,double r,double sig,int t){
  if(sig==0.0 || sig==1.0) return sig;
  double re=(t==2?std::fabs(r):r); if(t==1) re=-re;
  double tt=tq(n-2,t==2?sig/2:sig);
  // Critical r keeps the sign of tt. pwr drops it, which is wrong for one-sided
  // sig.level > 0.5 and stops it solving for sig.level.
  double rc=tt/std::sqrt(tt*tt+n-2), zr=std::atanh(re)+re/(2*(n-1)), zrc=std::atanh(rc);
  if(t==2) return lo((zr-zrc)*std::sqrt(n-3))+lo((-zr-zrc)*std::sqrt(n-3));
  return lo((zr-zrc)*std::sqrt(n-3));
}
static double pw_anova(double f,double k,double n,double sig){
  if(sig==0.0 || sig==1.0) return sig;
  double d1=k-1,d2=(n-1)*k,l=k*n*f*f;
  double fc=fq(d1,d2,sig);
  // Boost's non_central_f complement is wrong at lambda = 0 (returns sig-1)
  if(l==0.0) return sig;
  return cdf(complement(non_central_f(d1,d2,l),fc));
}
static double pw_chisq(double w,double N,double df,double sig){
  if(sig==0.0 || sig==1.0) return sig;
  double kc=chiq(df,sig);
  return cdf(complement(non_central_chi_squared(df,N*w*w),kc));
}
static double pw_f2(double u,double v,double f2,double sig){
  if(sig==0.0 || sig==1.0) return sig;
  double l=f2*(u+v+1), fc=fq(u,v,sig);
  // Boost's non_central_f complement is wrong at lambda = 0 (returns sig-1)
  if(l==0.0) return sig;
  return cdf(complement(non_central_f(u,v,l),fc));
}
// Power of a t test with nu degrees of freedom and noncentrality ncp
static double pw_nct(double nu,double ncp,double sig,int t){
  non_central_t T(nu,ncp);
  double q=tq(nu,t==2?sig/2:sig);
  if(t==3) return cdf(complement(T,q));
  if(t==1) return cdf(T,-q);
  // Two-sided: T^2 is noncentral F(1, nu, ncp^2), which gives both tails in one much
  // cheaper call. Keep to T itself where q^2/nu is so large that 1 - x would lose
  // digits inside the F, and for a zero effect (see pw_anova).
  double q2=q*q, l=ncp*ncp;
  if(l>0.0 && q2<1e3*nu) return cdf(complement(non_central_f(1,nu,l),q2));
  return cdf(complement(T,q))+cdf(T,-q);
}
static double pw_t(double d,double n,double sig,int t,int ts){
  if(sig==0.0 || sig==1.0) return sig;
  double nu=(n-1)*ts, ncp=std::sqrt(n/(double)ts)*d;
  return pw_nct(nu,ncp,sig,t);
}
static double pw_t2n(double d,double n1,double n2,double sig,int t){
  if(sig==0.0 || sig==1.0) return sig;
  double nu=n1+n2-2, ncp=d*std::sqrt(n1*n2/(n1+n2));
  return pw_nct(nu,ncp,sig,t);
}

// McNemar test, Connor (1987). p10, p01: discordant-pair probabilities; n: pairs.
static double pw_mcnemar(double p10,double p01,double n,double sig,int t){
  if(sig==0.0 || sig==1.0) return sig;
  double phi=p10+p01, del=p10-p01;
  double m=del*std::sqrt(n), s0=std::sqrt(phi), s1=std::sqrt(phi-del*del);
  double q=zq(t==2?sig/2:sig)*s0;
  if(t==2) return lo((m-q)/s1)+lo((-m-q)/s1);
  return lo(((t==3?m:-m)-q)/s1);
}

// ---------------------------------------------------------------------------
// effect sizes (exported)
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector es_h_cpp(NumericVector p1,NumericVector p2){
  R_xlen_t a=p1.size(), b=p2.size(), N=(a==0||b==0)?0:std::max(a,b);
  if(N>0 && (N%a || N%b)) Rcpp::stop("p1 and p2 must have compatible lengths");
  NumericVector o(N);
  for(R_xlen_t i=0;i<N;++i) o[i]=2*std::asin(std::sqrt(p1[i%a]))-2*std::asin(std::sqrt(p2[i%b]));
  return o;
}
// Cohen's conventional effect sizes
// [[Rcpp::export]]
double cohen_es_cpp(std::string test,std::string size){
  int j = size=="small" ? 0 : size=="medium" ? 1 : size=="large" ? 2 : -1;
  if(j<0) Rcpp::stop("size must be \"small\", \"medium\", or \"large\"");
  static const double pt[]={0.20,0.50,0.80}, rx[]={0.10,0.30,0.50},
                      av[]={0.10,0.25,0.40}, f2[]={0.02,0.15,0.35};
  if(test=="p" || test=="t")     return pt[j];
  if(test=="r" || test=="chisq") return rx[j];
  if(test=="anov")               return av[j];
  if(test=="f2")                 return f2[j];
  Rcpp::stop("test must be \"p\", \"t\", \"r\", \"anov\", \"chisq\", or \"f2\"");
}
// [[Rcpp::export]]
double es_w1_cpp(NumericVector P0,NumericVector P1){
  same_len(P0.size(),P1.size(),"P0 and P1");
  double s=0; for(int i=0;i<P0.size();++i){double d=P1[i]-P0[i]; s+=d*d/P0[i];} return std::sqrt(s);
}
// [[Rcpp::export]]
double es_w2_cpp(NumericMatrix P){
  int nr=P.nrow(),nc=P.ncol(); NumericVector pi(nr),pj(nc);
  for(int i=0;i<nr;++i)for(int j=0;j<nc;++j){pi[i]+=P(i,j);pj[j]+=P(i,j);}
  double s=0;
  for(int i=0;i<nr;++i)for(int j=0;j<nc;++j){double e=pi[i]*pj[j],d=P(i,j)-e; s+=d*d/e;}
  return std::sqrt(s);
}

// ---------------------------------------------------------------------------
// scalar solvers (exported): which in {"power", <param>}; returns solved scalar
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
double solve_2p(std::string which,double h,double n,double sig,double power,std::string alt){
  int t=tside_of(alt);
  if(which=="power")     return pw_2p(h,n,sig,t);
  if(which=="h")         return root_es([&](double x){return pw_2p(x,n,sig,t);},power,t);
  if(which=="n")         return root([&](double x){return pw_2p(h,x,sig,t);},power,NLO,1e5,NLO,NHI);
  if(which=="sig.level") return root([&](double x){return pw_2p(h,n,x,t);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_2p2n(std::string which,double h,double n1,double n2,double sig,double power,std::string alt){
  int t=tside_of(alt);
  if(which=="power")     return pw_2p2n(h,n1,n2,sig,t);
  if(which=="h")         return root_es([&](double x){return pw_2p2n(x,n1,n2,sig,t);},power,t);
  if(which=="n1")        return root([&](double x){return pw_2p2n(h,x,n2,sig,t);},power,NLO,1e5,NLO,NHI);
  if(which=="n2")        return root([&](double x){return pw_2p2n(h,n1,x,sig,t);},power,NLO,1e5,NLO,NHI);
  if(which=="sig.level") return root([&](double x){return pw_2p2n(h,n1,n2,x,t);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_p(std::string which,double h,double n,double sig,double power,std::string alt){
  int t=tside_of(alt);
  if(which=="power")     return pw_p(h,n,sig,t);
  if(which=="h")         return root_es([&](double x){return pw_p(x,n,sig,t);},power,t);
  if(which=="n")         return root([&](double x){return pw_p(h,x,sig,t);},power,NLO,1e5,NLO,NHI);
  if(which=="sig.level") return root([&](double x){return pw_p(h,n,x,t);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_norm(std::string which,double d,double n,double sig,double power,std::string alt){
  int t=tside_of(alt);
  if(which=="power")     return pw_norm(d,n,sig,t);
  if(which=="d")         return root_es([&](double x){return pw_norm(x,n,sig,t);},power,t);
  if(which=="n")         return root([&](double x){return pw_norm(d,x,sig,t);},power,1+1e-10,1e5,1+1e-10,NHI);
  if(which=="sig.level") return root([&](double x){return pw_norm(d,n,x,t);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_r(std::string which,double n,double r,double sig,double power,std::string alt){
  int t=tside_of(alt);
  if(which=="power")     return pw_r(n,r,sig,t);
  if(which=="n")         return root([&](double x){return pw_r(x,r,sig,t);},power,4+1e-10,1e5,4+1e-10,NHI);
  if(which=="r")         return root([&](double x){return pw_r(n,x,sig,t);},power,(t==2?SLO:-SHI),SHI,(t==2?SLO:-SHI),SHI);
  if(which=="sig.level") return root([&](double x){return pw_r(n,r,x,t);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_anova(std::string which,double f,double k,double n,double sig,double power){
  if(which=="power")     return pw_anova(f,k,n,sig);
  if(which=="f")         return root([&](double x){return pw_anova(x,k,n,sig);},power,ELO,EHI,ELO,20);
  if(which=="n")         return root([&](double x){return pw_anova(f,k,x,sig);},power,NLO,1e5,NLO,NHI);
  if(which=="k")         return root([&](double x){return pw_anova(f,x,n,sig);},power,2+1e-10,1e4,2+1e-10,NHI);
  if(which=="sig.level") return root([&](double x){return pw_anova(f,k,n,x);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_chisq(std::string which,double w,double N,double df,double sig,double power){
  if(which=="power")     return pw_chisq(w,N,df,sig);
  if(which=="w")         return root([&](double x){return pw_chisq(x,N,df,sig);},power,ELO,EHI,ELO,20);
  if(which=="N")         return root([&](double x){return pw_chisq(w,x,df,sig);},power,1+1e-10,1e6,1+1e-10,NHI);
  if(which=="sig.level") return root([&](double x){return pw_chisq(w,N,df,x);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_f2(std::string which,double u,double v,double f2,double sig,double power){
  if(which=="power")     return pw_f2(u,v,f2,sig);
  if(which=="u")         return root([&](double x){return pw_f2(x,v,f2,sig);},power,1+1e-10,1e4,1+1e-10,NHI);
  if(which=="v")         return root([&](double x){return pw_f2(u,x,f2,sig);},power,1+1e-10,1e6,1+1e-10,NHI);
  if(which=="f2")        return root([&](double x){return pw_f2(u,v,x,sig);},power,ELO,EHI,ELO,20);
  if(which=="sig.level") return root([&](double x){return pw_f2(u,v,f2,x);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_t(std::string which,double d,double n,double sig,double power,std::string type,std::string alt){
  int t=tside_of(alt); int ts=tsample_of(type);
  if(which=="power")     return pw_t(d,n,sig,t,ts);
  if(which=="d")         return root_es([&](double x){return pw_t(x,n,sig,t,ts);},power,t);
  if(which=="n")         return root([&](double x){return pw_t(d,x,sig,t,ts);},power,NLO,1e5,NLO,NHI);
  if(which=="sig.level") return root([&](double x){return pw_t(d,n,x,t,ts);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }
// [[Rcpp::export]]
double solve_t2n(std::string which,double d,double n1,double n2,double sig,double power,std::string alt){
  int t=tside_of(alt);
  if(which=="power")     return pw_t2n(d,n1,n2,sig,t);
  if(which=="d")         return root_es([&](double x){return pw_t2n(x,n1,n2,sig,t);},power,t);
  if(which=="n1")        return root([&](double x){return pw_t2n(d,x,n2,sig,t);},power,NLO,1e5,NLO,NHI);
  if(which=="n2")        return root([&](double x){return pw_t2n(d,n1,x,sig,t);},power,NLO,1e5,NLO,NHI);
  if(which=="sig.level") return root([&](double x){return pw_t2n(d,n1,n2,x,t);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }

// [[Rcpp::export]]
double solve_mcnemar(std::string which,double p10,double p01,double n,double sig,double power,std::string alt){
  int t=tside_of(alt);
  if(which=="power")     return pw_mcnemar(p10,p01,n,sig,t);
  if(which=="n")         return root([&](double x){return pw_mcnemar(p10,p01,x,sig,t);},power,1+1e-10,1e5,1+1e-10,NHI);
  if(which=="sig.level") return root([&](double x){return pw_mcnemar(p10,p01,n,x,t);},power,SLO,SHI,SLO,SHI);
  Rcpp::stop("bad 'which'"); }

// ---------------------------------------------------------------------------
// vectorized grid entry points (exported): one call = whole surface
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector grid_2p(NumericVector h,NumericVector n,NumericVector sig,std::string alt){
  int t=tside_of(alt); R_xlen_t N=h.size(); NumericVector o(N);
  same_len(N,n.size(),"h and n");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({h[i],n[i],s}) ? NA_REAL : pw_2p(h[i],n[i],s,t);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_2p2n(NumericVector h,NumericVector n1,NumericVector n2,NumericVector sig,std::string alt){
  int t=tside_of(alt); R_xlen_t N=h.size(); NumericVector o(N);
  same_len(N,n1.size(),"h, n1, and n2");
  same_len(N,n2.size(),"h, n1, and n2");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({h[i],n1[i],n2[i],s}) ? NA_REAL : pw_2p2n(h[i],n1[i],n2[i],s,t);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_p(NumericVector h,NumericVector n,NumericVector sig,std::string alt){
  int t=tside_of(alt); R_xlen_t N=h.size(); NumericVector o(N);
  same_len(N,n.size(),"h and n");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({h[i],n[i],s}) ? NA_REAL : pw_p(h[i],n[i],s,t);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_norm(NumericVector d,NumericVector n,NumericVector sig,std::string alt){
  int t=tside_of(alt); R_xlen_t N=d.size(); NumericVector o(N);
  same_len(N,n.size(),"d and n");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({d[i],n[i],s}) ? NA_REAL : pw_norm(d[i],n[i],s,t);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_r(NumericVector n,NumericVector r,NumericVector sig,std::string alt){
  int t=tside_of(alt); R_xlen_t N=n.size(); NumericVector o(N);
  same_len(N,r.size(),"n and r");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({n[i],r[i],s}) ? NA_REAL : pw_r(n[i],r[i],s,t);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_anova(NumericVector f,NumericVector k,NumericVector n,NumericVector sig){
  R_xlen_t N=f.size(); NumericVector o(N);
  same_len(N,k.size(),"f, k, and n");
  same_len(N,n.size(),"f, k, and n");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({f[i],k[i],n[i],s}) ? NA_REAL : pw_anova(f[i],k[i],n[i],s);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_chisq(NumericVector w,NumericVector N_,NumericVector df,NumericVector sig){
  R_xlen_t N=w.size(); NumericVector o(N);
  same_len(N,N_.size(),"w, N, and df");
  same_len(N,df.size(),"w, N, and df");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({w[i],N_[i],df[i],s}) ? NA_REAL : pw_chisq(w[i],N_[i],df[i],s);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_f2(NumericVector u,NumericVector v,NumericVector f2,NumericVector sig){
  R_xlen_t N=u.size(); NumericVector o(N);
  same_len(N,v.size(),"u, v, and f2");
  same_len(N,f2.size(),"u, v, and f2");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({u[i],v[i],f2[i],s}) ? NA_REAL : pw_f2(u[i],v[i],f2[i],s);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_t(NumericVector d,NumericVector n,NumericVector sig,std::string type,std::string alt){
  int t=tside_of(alt); int ts=tsample_of(type); R_xlen_t N=d.size(); NumericVector o(N);
  same_len(N,n.size(),"d and n");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({d[i],n[i],s}) ? NA_REAL : pw_t(d[i],n[i],s,t,ts);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_t2n(NumericVector d,NumericVector n1,NumericVector n2,NumericVector sig,std::string alt){
  int t=tside_of(alt); R_xlen_t N=d.size(); NumericVector o(N);
  same_len(N,n1.size(),"d, n1, and n2");
  same_len(N,n2.size(),"d, n1, and n2");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({d[i],n1[i],n2[i],s}) ? NA_REAL : pw_t2n(d[i],n1[i],n2[i],s,t);
  }
  return o; }
// [[Rcpp::export]]
NumericVector grid_mcnemar(NumericVector p10,NumericVector p01,NumericVector n,NumericVector sig,std::string alt){
  int t=tside_of(alt); R_xlen_t N=p10.size(); NumericVector o(N);
  same_len(N,p01.size(),"p10, p01, and n");
  same_len(N,n.size(),"p10, p01, and n");
  sig_len(sig,N);
  for(R_xlen_t i=0;i<N;++i){
    double s=sig_at(sig,i);
    o[i]=any_nan({p10[i],p01[i],n[i],s}) ? NA_REAL : pw_mcnemar(p10[i],p01[i],n[i],s,t);
  }
  return o; }
