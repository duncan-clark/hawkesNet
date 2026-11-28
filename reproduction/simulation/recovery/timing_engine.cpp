#include <Rcpp.h>
#include <array>
#include <cmath>
using namespace Rcpp;

// Exact exponential memory with forward analytic derivatives. The two network
// coefficients are shared across components. No event or lag is discarded.
struct Jet { double v=0.; std::array<double,16> d{}; };

// par = log_mu, log_K[1:S], log_beta[1:S], gamma_birth (M1/M2),
//       gamma_change (M2 only), delta (only when data$batch is true).
// [[Rcpp::export]]
List nested_evaluate(List data, NumericVector par, int model, double start,
                     double end, NumericVector baseline,
                     NumericVector base_intervals, bool details=false) {
 if(model<0 || model>2 || start<0 || end<=start)stop("Invalid model/window");
 NumericVector times=data["times"],initial=data["initial"],tz=data["tz"],
               tw=data["tw"],cz=data["cz"];
 IntegerVector tp=data["tp"],cp=data["cp"],tu=data["tu"],cu=data["cu"];
 int S=as<int>(data["S"]),P=initial.size(),N=times.size();
 bool batch=data.containsElementNamed("batch") && as<bool>(data["batch"]);
 NumericVector tx=batch?as<NumericVector>(data["tx"]):NumericVector(tw.size());
 int ib=1+2*S,ic=ib+1,id=ib+(model>0)+(model==2),D=id+batch;
 if(S<1 || D>16 || par.size()!=D || baseline.size()!=N ||
    base_intervals.size()!=N+1 || tp.size()!=N+1 || cp.size()!=N+1)
  stop("Parameter or data dimension mismatch");
 if(tp[0]!=0 || cp[0]!=0 || tp[N]!=tu.size() || cp[N]!=cu.size() ||
    tw.size()!=tu.size() || tz.size()!=tu.size() || tx.size()!=tu.size() || cz.size()!=cu.size())
  stop("Invalid sparse arrays");
 for(double p:par)if(!R_finite(p))stop("Nonfinite parameter");
 for(int i=0;i<N;i++)if(times[i]<0 || (i && times[i]<=times[i-1]))stop("Times must increase");
 for(int u:tu)if(u<0 || u>=P)stop("Invalid trigger source");
 for(int u:cu)if(u<0 || u>=P)stop("Invalid changed source");
 auto add=[&](Jet a,const Jet &b){a.v+=b.v;for(int k=0;k<D;k++)a.d[k]+=b.d[k];return a;};
 auto mul=[&](const Jet&a,const Jet&b){Jet c;c.v=a.v*b.v;for(int k=0;k<D;k++)c.d[k]=a.d[k]*b.v+a.v*b.d[k];return c;};
 auto subtract=[&](Jet a,const Jet&b){a.v-=b.v;for(int k=0;k<D;k++)a.d[k]-=b.d[k];return a;};
 auto exponential=[&](Jet a){double v=std::exp(a.v);for(int k=0;k<D;k++)a.d[k]*=v;a.v=v;return a;};
 auto constant=[](double v){Jet a;a.v=v;return a;};
 auto positive=[&](int k){Jet a;a.v=std::exp(par[k]);a.d[k]=a.v;return a;};
 Jet mu=positive(0),ll,integral;
 std::vector<Jet>K(S),A(S),node(model==2?P*S:0);
 std::vector<double>beta(S),z(initial.begin(),initial.end()),last(P,0.);
 for(int s=0;s<S;s++){K[s]=positive(1+s);beta[s]=std::exp(par[1+S+s]);}
 auto advance=[&](Jet &a,int s,double dt){
  double x=beta[s]*dt,e=std::exp(-x),old=a.v;
  if(e==0){a=Jet();return;}
  a.v*=e;for(int k=0;k<D;k++)a.d[k]*=e;
  a.d[1+S+s]-=e*x*old;
 };
 auto touch=[&](int u,double t){for(int s=0;s<S;s++)advance(node[u*S+s],s,t-last[u]);last[u]=t;};
 auto current=[&](double x){Jet a;if(model==2){a.v=par[ic]*x;a.d[ic]=x;}return exponential(a);};
 auto frozen=[&](double x,double logn,double weight){Jet a;
  if(model>0){a.v=par[ib]*x;a.d[ib]=x;}
  if(model==2){a.v-=par[ic]*x;a.d[ic]=-x;}
  if(batch){a.v+=par[id]*logn;a.d[id]=logn;}
  return mul(constant(weight),exponential(a));
 };
 NumericVector rates(N),interval(N+1),contributions(N+1);
 NumericMatrix scores(details?N+1:0,D),post(details?N:0,S);
 double previous=0.;
 for(int i=0;i<=N;i++){
  double right=std::min(i<N?times[i]:end,end),left=std::max(previous,start);
  Jet mass=mul(mu,constant(base_intervals[i])),event;
  if(right>left)for(int s=0;s<S;s++){
   Jet a=A[s];advance(a,s,left-previous);
   double width=right-left,x=beta[s]*width;
   Jet J;J.v=-std::expm1(-x)/beta[s];
   J.d[1+S+s]=width*std::exp(-x)-J.v;
   if(x<1e-4)J.d[1+S+s]=width*(-x/2+x*x/3-x*x*x/8+x*x*x*x/30);
   mass=add(mass,mul(K[s],mul(a,J)));
  }
  integral=add(integral,mass);interval[i]=mass.v;
  bool done=i==N || times[i]>=end;
  if(!done){
   for(int s=0;s<S;s++)advance(A[s],s,times[i]-previous);
   if(times[i]>=start){
    Jet rate=mul(mu,constant(baseline[i]));
    for(int s=0;s<S;s++)rate=add(rate,mul(K[s],A[s]));
    if(!(rate.v>0) || !R_finite(rate.v))stop("Invalid intensity");
    rates[i]=rate.v;event.v=std::log(rate.v);
    for(int k=0;k<D;k++)event.d[k]=rate.d[k]/rate.v;
    ll=add(ll,event);
   }
  }
  contributions[i]=event.v-mass.v;
  if(details)for(int k=0;k<D;k++)scores(i,k)=event.d[k]-mass.d[k];
  if(done)break;
  if(model==2)for(int j=cp[i];j<cp[i+1];j++){
   int u=cu[j];touch(u,times[i]);Jet diff=subtract(current(cz[j]),current(z[u]));
   for(int s=0;s<S;s++)A[s]=add(A[s],mul(diff,node[u*S+s]));z[u]=cz[j];
  }
  // Each trigger is listed once; the same actor initiates every time scale.
  for(int j=tp[i];j<tp[i+1];j++){
   int u=tu[j];Jet w=frozen(tz[j],tx[j],tw[j]);
   if(model==2)touch(u,times[i]);
   Jet impulse=model==2?mul(w,current(z[u])):w;
   for(int s=0;s<S;s++){
    A[s]=add(A[s],impulse);
    if(model==2)node[u*S+s]=add(node[u*S+s],w);
   }
  }
  if(details)for(int s=0;s<S;s++)post(i,s)=K[s].v*A[s].v;
  previous=times[i];
 }
 ll=subtract(ll,integral);NumericVector gradient(D);
 for(int k=0;k<D;k++)gradient[k]=ll.d[k];
 List out=List::create(_["loglik"]=ll.v,_["gradient"]=gradient,_["compensator"]=integral.v);
 if(details){out["intensity"]=rates;out["interval_compensator"]=interval;
  out["contributions"]=contributions;out["score_matrix"]=scores;out["post_q"]=post;}
 return out;
}
