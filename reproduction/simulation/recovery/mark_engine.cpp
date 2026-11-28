#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;
double log_sigmoid(double x){return x>=0 ? -log1p(exp(-x)) : x-log1p(exp(x));}
// Exact degree-histogram aggregation: every eligible target remains in the PMF.
// [[Rcpp::export]]
List growing_marks(List data, NumericVector par, std::string family, bool details=false){
 IntegerMatrix ha=data["ha"],hd=data["hd"],ya=data["ya"],yd=data["yd"];
 IntegerVector births=data["births"],nodes=data["node_count"];
 int n=ha.nrow(),D=ha.ncol();double ma=exp(par[0]),md=exp(par[1]),mn=exp(par[2]);
 NumericVector grad(5),contribution(n);double total=0;
 for(int i=0;i<n;i++){
  double H=0,ll=births[i]*par[2]-mn-lgamma(births[i]+1.)-log((double)nodes[i]);
  grad[2]+=births[i]-mn;bool active[2]={false,false};
  for(int o=0;o<2;o++){
   IntegerMatrix h=o?hd:ha,y=o?yd:ya;double m=o?md:ma,maxw=R_NegInf;
   std::vector<double>lw(D),d1(D),d2(D);
   for(int d=0;d<D;d++){
    if(family=="PA"){lw[d]=par[3+o]*log1p(d);d1[d]=o?0:log1p(d);d2[d]=o?log1p(d):0;}
    else{double x=(o?1.-d:d)/3.,eta=par[3]+par[4]*x;lw[d]=log_sigmoid(eta);d1[d]=exp(log_sigmoid(-eta));d2[d]=d1[d]*x;}
    if(h(i,d)>0)maxw=std::max(maxw,lw[d]);
   }
   if(!R_finite(maxw))continue;
   active[o]=true;H+=m;double den=0,e1=0,e2=0;
   for(int d=0;d<D;d++)if(h(i,d)>0){double w=h(i,d)*exp(lw[d]-maxw);den+=w;e1+=w*d1[d];e2+=w*d2[d];}
   e1/=den;e2/=den;double ln=log(den)+maxw;grad[o]-=m;
   for(int d=0;d<D;d++)if(y(i,d)>0){
    double lr=par[o]+lw[d]-ln,r=exp(lr),F,logterm;
    if(r<1e-5){F=1+r/2+r*r/12;logterm=lr+r/2+r*r/24;}
    else{F=r/(-expm1(-r));logterm=r+log(-expm1(-r));}
    double c=y(i,d);ll+=c*logterm;grad[o]+=c*F;grad[3]+=c*F*(d1[d]-e1);grad[4]+=c*F*(d2[d]-e2);
   }
  }
  ll-=H+log(-expm1(-H));double corr=exp(-H)/(-expm1(-H));
  if(active[0])grad[0]-=ma*corr;if(active[1])grad[1]-=md*corr;
  contribution[i]=ll;total+=ll;
 }
 List out=List::create(_["loglik"]=total,_["gradient"]=grad);
 if(details)out["contributions"]=contribution;return out;
}
