// Compiled after the CRAN graph.
namespace {
using Vec = std::vector<double>;
using Ints = std::vector<int>;
using Stats = std::array<double,12>;
using Match = std::pair<int,int>;
struct Block {
 Ints nodes;
 std::vector<Match> pairs; // local endpoint positions
 bool shared;
};
struct Risk {
 int source;
 std::vector<bool> deletion, shared, copying, upgrade;
 std::vector<Block> blocks;
 Ints singles;
 double log_out;

 Risk(const CranGraph& g,int u,int old_n):source(u),deletion(g.names.size()),
    shared(g.names.size()),copying(g.names.size()),upgrade(g.names.size()),
    log_out(std::log1p(g.out[u].size())) {
  for(int v:g.out[u])deletion[v]=true;
  std::vector<bool> shared_family(g.fn.size());
  for(int id:g.personnel[g.family[u]])
   for(int f:g.personnel_families.at(id))shared_family[f]=true;
  for(size_t v=0;v<shared.size();++v)shared[v]=shared_family[g.family[v]];
  if(g.out[u].empty()){
   int prev=g.previous_major(u,old_n);
   if(prev>=0)for(int v:g.out[prev])copying[v]=true;
  }
  std::map<int,std::vector<Match>> by_family;
  for(int old:g.out[u])for(int newer:g.fn[g.family[old]])
   if(newer!=u&&!deletion[newer]&&g.major[newer]>g.major[old]){
    by_family[g.family[old]].emplace_back(old,newer);
    upgrade[newer]=true;
   }
  std::vector<bool> grouped(g.names.size());
  for(const auto& entry:by_family){
   Block block;block.shared=shared_family[entry.first];
   std::map<int,int> local;
   auto position=[&](int v){
    auto inserted=local.emplace(v,local.size());
    if(inserted.second)block.nodes.push_back(v);
    grouped[v]=true;
    return inserted.first->second;
   };
   for(auto pair:entry.second){
    int old=position(pair.first),newer=position(pair.second);
    block.pairs.emplace_back(old,newer);
   }
   if(block.nodes.size()>22)stop("Migration block exceeds exact enumeration limit");
   blocks.push_back(std::move(block));
  }
  for(int v=0;v<(int)g.names.size();++v)if(v!=u&&!grouped[v])singles.push_back(v);
 }

 Stats features(const CranGraph& g,double t,const Ints& edits) const {
  Stats x{};
  for(int v:edits){
   double d=g.in[v].size(),age=(t-g.born[v])/365.25;
   if(deletion[v]){
    x[5]++; x[6]+=log_out; x[7]-=std::log(d); x[8]-=age; x[9]+=shared[v];
   }else{
    x[0]+=std::log1p(d); x[1]-=age; x[2]+=copying[v]; x[3]+=upgrade[v]; x[4]+=shared[v];
   }
  }
  // With the sparse migration blocks, a family contributes at most once.
  for(const auto& b:blocks)for(auto pair:b.pairs)
   if(std::find(edits.begin(),edits.end(),b.nodes[pair.first])!=edits.end() &&
      std::find(edits.begin(),edits.end(),b.nodes[pair.second])!=edits.end()){
    x[10]++;x[11]+=b.shared;break;
   }
  return x;
 }
 Vec logits(const CranGraph& g,double t,const Vec& b) const {
  Vec logw(g.names.size());
  double d_intercept=b[5]+b[6]*log_out;
  for(int v=0;v<(int)g.names.size();++v){
   double d=g.in[v].size(), age=(t-g.born[v])/365.25;
   logw[v]=deletion[v]?d_intercept-b[7]*std::log(d)-b[8]*age+b[9]*shared[v]:
     b[0]*std::log1p(d)-b[1]*age+b[2]*copying[v]+b[3]*upgrade[v]+b[4]*shared[v];
  }
  return logw;
 }
};

unsigned draw_mass(const Vec& w){
 double total=std::accumulate(w.begin(),w.end(),0.);
 if(!(total>0.)||!std::isfinite(total))stop("Invalid conditional sampling mass");
 double r=R::runif(0,total);
 for(size_t j=0;j<w.size();++j)if((r-=w[j])<0.)return j;
 return std::max_element(w.begin(),w.end())-w.begin();
}
int count_bits(unsigned mask){return __builtin_popcount(mask);}
unsigned pair_mask(const Match& pair){return (1u<<pair.first)|(1u<<pair.second);}

Vec poisson_binomial(const Vec& probabilities,int k){
 Vec counts(k+1);counts[0]=1.;
 int current=0;
 for(double p:probabilities){
  if(p==0.)continue;
  current=std::min(k,current+1);
  for(int j=current;j>0;--j)counts[j]=(1-p)*counts[j]+p*counts[j-1];
  counts[0]*=1-p;
 }
 return counts;
}

// The log-odds tilt leaves the conditional distribution at size k unchanged.
// Draw only successes using the cumulative hazard of the independent trials.
Vec singleton_hazard(const Ints& nodes,const Vec& log_odds,int k){
 double mx=-INFINITY,lo=INFINITY;
 for(int v:nodes){mx=std::max(mx,log_odds[v]);lo=std::min(lo,log_odds[v]);}
 double sum=0.;
 for(int v:nodes)sum+=std::exp(log_odds[v]-mx);
 double shift=std::log(k/sum)-mx,lower=-mx-32.,upper=-lo+32.;
 for(int iter=0;iter<12;++iter){
  double mean=0.,variance=0.;
  for(int v:nodes){double p=logistic(log_odds[v]+shift);mean+=p;variance+=p*(1-p);}
  if(std::abs(mean-k)<.15)break;
  if(mean<k)lower=shift;else upper=shift;
  double step=shift+(k-mean)/variance;
  shift=step>lower&&step<upper?step:(lower+upper)/2.;
 }
 Vec hazard;hazard.reserve(nodes.size());
 double total=0.;
 for(int v:nodes){total+=sp(log_odds[v]+shift);hazard.push_back(total);}
 return hazard;
}

// Used if the faster rejection sampler exhausts its attempts. Conditional
// on k, the mass of a subset is proportional to the product of its odds.
Ints exact_fixed_subset(const Ints& nodes, const Vec& log_odds, int k) {
  const size_t stride = static_cast<size_t>(k) + 1;
  Vec prefix((nodes.size() + 1) * stride, -INFINITY);
  prefix[0] = 0.0;
  for (size_t i = 1; i <= nodes.size(); ++i) {
    const double odds = log_odds[nodes[i - 1]];
    const size_t row = i * stride;
    prefix[row] = 0.0;
    for (size_t j = 1; j <= std::min(i, stride - 1); ++j) {
      const double without = prefix[row - stride + j];
      const double with = odds + prefix[row - stride + j - 1];
      const double largest = std::max(without, with);
      if (std::isfinite(largest))
        prefix[row + j] = largest + std::log1p(std::exp(-std::abs(without - with)));
    }
  }
  if (!std::isfinite(prefix[nodes.size() * stride + k]))
    stop("Requested edit count has zero or nonfinite weight");
  Ints selected;
  for (size_t i = nodes.size(); i > 0 && k > 0; --i) {
    const double with = log_odds[nodes[i - 1]] + prefix[(i - 1) * stride + k - 1];
    if (std::log(R::runif(0.0, 1.0)) < with - prefix[i * stride + k]) {
      selected.push_back(nodes[i - 1]);
      --k;
    }
  }
  if (k != 0) stop("Conditional subset draw has the wrong size");
  std::reverse(selected.begin(), selected.end());
  return selected;
}
Ints fixed_subset(const Ints& nodes,const Vec& log_odds,int k,std::map<int,Vec>& cache){
 if(k==0)return {};
 if(k==(int)nodes.size())return nodes;
 if(k<0||k>(int)nodes.size())stop("Infeasible singleton count");
 auto found=cache.find(k);
 if(found==cache.end())found=cache.emplace(k,singleton_hazard(nodes,log_odds,k)).first;
 const Vec& hazard=found->second;
 double total=hazard.back();
 for(int attempt=0;attempt<100000;++attempt){
  Ints picked;
  double h=R::rexp(1.);
  auto it=hazard.begin();
  while(h<total && picked.size()<=size_t(k)){
   it=std::upper_bound(it,hazard.end(),h);
   picked.push_back(nodes[it-hazard.begin()]);
   h=*it+R::rexp(1.);
   ++it;
  }
  if(picked.size()==size_t(k))return picked;
 }
 return exact_fixed_subset(nodes, log_odds, k);
 return {};
}

struct CountLaw {
 Vec log_odds;
 Vec single_counts;
 std::vector<Vec> block_mass, prefix;
 int k;
 mutable std::map<int,Vec> hazard_cache;

 CountLaw(int size,Vec odds,Vec single,std::vector<Vec> blocks)
   :log_odds(std::move(odds)),single_counts(std::move(single)),block_mass(std::move(blocks)),k(size){
  prefix.push_back(single_counts);
  for(const Vec& mass:block_mass){
   Vec by_count(k+1),next(k+1);
   for(unsigned mask=0;mask<mass.size();++mask)
    if(count_bits(mask)<=k)by_count[count_bits(mask)]+=mass[mask];
   for(int i=0;i<=k;++i)for(int j=0;j<=k-i;++j)next[i+j]+=prefix.back()[i]*by_count[j];
   prefix.push_back(std::move(next));
  }
 }
 double probability() const {return prefix.back()[k];}
 Ints sample(const Risk& risk) const {
  Ints edits;
  int remaining=k;
  for(int b=(int)block_mass.size()-1;b>=0;--b){
   const Vec& mass=block_mass[b];Vec p(mass.size());
   for(unsigned mask=0;mask<mass.size();++mask){
    int size=count_bits(mask);
    if(size<=remaining)p[mask]=mass[mask]*prefix[b][remaining-size];
   }
   unsigned chosen=draw_mass(p);
   for(size_t j=0;j<risk.blocks[b].nodes.size();++j)
    if(chosen&(1u<<j))edits.push_back(risk.blocks[b].nodes[j]);
   remaining-=count_bits(chosen);
  }
  Ints rest=fixed_subset(risk.singles,log_odds,remaining,hazard_cache);
  edits.insert(edits.end(),rest.begin(),rest.end());
  return edits;
 }
};

CountLaw rhem_law(const Risk& risk,Vec logits,int k,double pair,double shared_pair){
 // A common odds tilt improves numeric conditioning and cancels at fixed k.
 double mx=-INFINITY,sum=0.;
 for(size_t v=0;v<logits.size();++v)if((int)v!=risk.source)mx=std::max(mx,logits[v]);
 for(size_t v=0;v<logits.size();++v)if((int)v!=risk.source)sum+=std::exp(logits[v]-mx);
 double shift=std::log(k/sum)-mx;
 for(double& w:logits)w+=shift;
 Vec probs;probs.reserve(risk.singles.size());
 for(int v:risk.singles)probs.push_back(logistic(logits[v]));
 std::vector<Vec> masses;
 for(const auto& b:risk.blocks){
  Vec mass(1u<<b.nodes.size());
  for(unsigned mask=0;mask<mass.size();++mask){
   double weight=0.;
   for(size_t j=0;j<b.nodes.size();++j)if(mask&(1u<<j))weight+=logits[b.nodes[j]];
   for(auto p:b.pairs)if((mask&pair_mask(p))==pair_mask(p)){
    weight+=pair+shared_pair*b.shared;break;
   }
   mass[mask]=weight;
  }
  double largest=*std::max_element(mass.begin(),mass.end());
  for(double& w:mass)w=std::exp(w-largest);
  masses.push_back(std::move(mass));
 }
 return CountLaw(k,std::move(logits),poisson_binomial(probs,k),std::move(masses));
}

struct CSRate {
 Vec singles;
 std::vector<Vec> pairs;
};
CSRate cs_rates(const CranGraph& g,const Risk& risk,const Vec& p){
 // The fitted motif-free CS-pair coefficients are supplied by name in run.R.
 int u=risk.source,n=g.names.size();
 Vec rate(n);
 double sum_a=0.,sum_d=0.,sum_pair=0.;
 for(int v=0;v<n;++v)if(v!=u){
  double d=g.in[v].size(),b=(g.born[v]-365.)/365.25;
  if(risk.deletion[v]){
   rate[v]=std::exp(-p[5]*std::log(d)+p[7]*b+p[17]*risk.shared[v]);
   sum_d+=rate[v];
  }else{
   rate[v]=std::exp(p[2]*std::log1p(d)+p[3]*risk.copying[v]+p[6]*b+p[16]*risk.shared[v]);
   sum_a+=rate[v];
  }
 }
 std::vector<Vec> rates;
 for(const Block& b:risk.blocks){
  Vec w;
  for(auto pair:b.pairs){
   int old=b.nodes[pair.first],v=b.nodes[pair.second];
   double x=std::exp(p[13]*std::log1p(g.in[v].size())-p[14]*std::log((double)g.in[old].size())
                    +p[15]*(g.born[v]-365.)/365.25);
   w.push_back(x);sum_pair+=x;
  }
  rates.push_back(std::move(w));
 }
 if(sum_a>0.)for(int v=0;v<n;++v)if(v!=u&&!risk.deletion[v])rate[v]/=sum_a;
 if(sum_d>0.)for(int v:g.out[u])rate[v]/=sum_d;
 if(sum_pair>0.)for(size_t b=0;b<rates.size();++b)
  for(double& w:rates[b])w*=std::exp(p[18]*risk.blocks[b].shared)/sum_pair;
 return {std::move(rate),std::move(rates)};
}

struct CSCondition {
 CountLaw law;
 double log_count;
};

CSCondition cs_law(const Risk& risk,const CSRate& w,const Vec& p,int kind,int component,int k){
 double a=std::exp(p[0]+(kind==1?p[9]:kind==2?p[10]:0.)+p[11]*risk.log_out+component*p[19]);
 double d=std::exp(p[1]+p[12]*risk.log_out+component*p[20]);
 double m=std::exp(p[8]+component*p[21]);
 Vec rate(w.singles.size()),odds(w.singles.size()),singles;
 double total=0.;
 for(size_t v=0;v<rate.size();++v){
  rate[v]=(risk.deletion[v]?d:a)*w.singles[v];
  total+=rate[v];
  odds[v]=rate[v]>700. ? rate[v]+std::log1p(-std::exp(-rate[v])) : std::log(std::expm1(rate[v]));
 }
 singles.reserve(risk.singles.size());
 for(int v:risk.singles)singles.push_back(-std::expm1(-rate[v]));
 std::vector<Vec> masses;
 for(size_t b=0;b<risk.blocks.size();++b){
  const auto& block=risk.blocks[b];Vec mass(1u<<block.nodes.size());
  mass[0]=1.;
  auto stream=[&](double rho,unsigned added){
   total+=rho;
   double prob=-std::expm1(-rho);
   for(int mask=(int)mass.size()-1;mask>=0;--mask)if((unsigned(mask)|added)!=unsigned(mask)){
    double active=mass[mask]*prob;
    mass[mask]-=active;mass[unsigned(mask)|added]+=active;
   }
  };
  for(size_t j=0;j<block.nodes.size();++j){
   double rho=rate[block.nodes[j]];
   total-=rho;stream(rho,1u<<j);
  }
  for(size_t j=0;j<block.pairs.size();++j)
   stream(m*w.pairs[b][j],pair_mask(block.pairs[j]));
  masses.push_back(std::move(mass));
 }
 CountLaw law(k,std::move(odds),poisson_binomial(singles,k),std::move(masses));
 double log_count=std::log(law.probability())-(kind==0?std::log(-std::expm1(-total)):0.);
 return {std::move(law),log_count};
}

struct Release {
 double time;
 CharacterVector births,sources;
 NumericVector clocks;
 CharacterMatrix add,del;
 Ints sizes;
 Release(List record):time(as<double>(record["time"])),births(record["births"]),
  sources(record["sources"]),clocks(record["clocks"]),add(record["add"]),del(record["delete"]),
  sizes(sources.size()){
  std::map<std::string,int> counts;
  for(int j=0;j<add.nrow();++j)++counts[as<std::string>(add(j,0))];
  for(int j=0;j<del.nrow();++j)++counts[as<std::string>(del(j,0))];
  for(int j=0;j<sources.size();++j)sizes[j]=counts[as<std::string>(sources[j])];
 }
 void add_births(CranGraph& g) const {
  for(int j=0;j<births.size();++j)
   g.node(as<std::string>(births[j]),time,clocks[j]);
 }
 Edges edges(const CranGraph& g,const CharacterMatrix& x) const {
  Edges result;
  for(int j=0;j<x.nrow();++j)
   result.emplace(g.lookup.at(as<std::string>(x(j,0))),g.lookup.at(as<std::string>(x(j,1))));
  return result;
 }
};

Vec release_prior(const CranGraph& g,const Release& record,const Vec& rp,const Vec& tilt=Vec{}){
 int n=g.fn.size(),new_count=0;
 Ints majors,lines;
 for(auto name:record.births){
  std::string major=as<std::string>(name);
  auto f=g.flookup.find(major.substr(0,major.rfind('@')));
  if(f==g.flookup.end())++new_count;else majors.push_back(f->second);
 }
 for(auto name:record.sources){
  auto u=g.lookup.find(as<std::string>(name));
  if(u!=g.lookup.end())lines.push_back(u->second);
 }
 Vec m(n),u(n);
 for(int f=0;f<n;++f){
  double age=(record.time-g.last[f])/365.25;
  m[f]=age*(rp[3]+age*rp[4]);u[f]=age*(rp[9]+age*rp[10]);
  for(int j=0;j<4;++j){m[f]+=rp[5+j]*g.reach[f][j];u[f]+=rp[11+j]*g.reach[f][j];}
  if(!tilt.empty())u[f]+=tilt[f];
 }
 auto normalize=[](Vec& x){
  double largest=*std::max_element(x.begin(),x.end()),sum=0.;
  for(double& z:x){z=std::exp(z-largest);sum+=z;}
  for(double& z:x)z/=sum;
 };
 normalize(m);normalize(u);
 Vec logp={-sp(rp[18]),-sp(-rp[18])};
 for(int c=0;c<2;++c){
  double ln=rp[0]+c*rp[15],lm=std::exp(rp[1]+c*rp[16]),lu=std::exp(rp[2]+c*rp[17]);
  double total=std::exp(ln)+lm+lu;
  logp[c]+=new_count*ln-total-std::log(-std::expm1(-total));
  for(int f:majors)logp[c]+=std::log(std::expm1(lm*m[f]));
  for(int line:lines){
   int f=g.family[line];
   logp[c]+=std::log(std::expm1(lu*u[f]/g.fn[f].size()));
  }
 }
 return logp;
}

void apply_personnel(CranGraph& g,const std::string& name,const Ints& ids){
 int f=g.flookup.at(name);
 for(int id:g.personnel[f]){
  auto& members=g.personnel_families.at(id);
  members.erase(std::remove(members.begin(),members.end(),f),members.end());
 }
 g.personnel[f]=ids;
 for(int id:ids)g.personnel_families[id].push_back(f);
}

std::vector<Release> as_schedule(List records){
 std::vector<Release> events;
 events.reserve(records.size());
 for(List record:records)events.emplace_back(record);
 return events;
}
}

// [[Rcpp::export]]
List rhem_choice_data(List state,List records,List history,int controls){
 CranGraph g(state);
 if(!g.has_personnel||controls<1)stop("Missing personnel or control count");
 auto events=as_schedule(records);
 int groups=0;
 for(const auto& record:events)for(int k:record.sizes)groups+=k>0;
 NumericMatrix x(groups*(controls+1),12);NumericVector offset(x.nrow());
 IntegerVector bins=history["bin"];CharacterVector packages=history["package"];
 List people=history["people"];
 std::map<std::string,Ints> known;
 int h=0,row=0;
 for(size_t j=0;j<events.size();++j){
  const auto& record=events[j];
  int old_n=g.names.size();
  record.add_births(g);
  for(auto name:record.births){
   std::string major=as<std::string>(name),package=major.substr(0,major.rfind('@'));
   auto old=known.find(package);
   if(old!=known.end())apply_personnel(g,package,old->second);
  }
  int bin=2577168+std::llround(record.time*144.);
  while(h<bins.size()&&bins[h]<=bin){
   std::string name=as<std::string>(packages[h]);
   Ints ids=as<Ints>(people[h]);
   if(g.flookup.count(name))apply_personnel(g,name,ids);
   known[name]=std::move(ids);++h;
  }
  Edges add=record.edges(g,record.add),del=record.edges(g,record.del);
  for(int line=0;line<record.sources.size();++line){
   int k=record.sizes[line];
   if(k==0)continue;
   int u=g.lookup.at(as<std::string>(record.sources[line]));
   Risk risk(g,u,old_n);
   // Importance-sample controls with a fixed full-support proposal.
   // A separate centering for deletions keeps those edits represented.
   Vec base={.9,.18,4.,2.,3.,0.,0.,.15,0.,-.35,2.,.5};
   Vec logits=risk.logits(g,record.time,base);
   double ma=0.,md=0.;
   for(size_t v=0;v<logits.size();++v)if((int)v!=u)
    (risk.deletion[v]?md:ma)+=std::exp(logits[v]);
   double shift=md>0.?std::log(.22*ma/(.78*md)):0.;
   for(int v:g.out[u])logits[v]+=shift;
   base[5]=shift;
   auto proposal=rhem_law(risk,std::move(logits),k,base[10],base[11]);
   Ints observed;
   for(const Edges* edits:{&add,&del})
    for(auto it=edits->lower_bound({u,-1});it!=edits->end()&&it->first==u;++it)
     observed.push_back(it->second);
   if(observed.size()!=size_t(k))stop("Recorded edit count mismatch");
   auto stats=risk.features(g,record.time,observed);
   for(int rep=0;rep<=controls;++rep){
    Stats a=rep==0?stats:risk.features(g,record.time,proposal.sample(risk));
    double q=0.;
    for(int i=0;i<12;++i){x(row,i)=a[i]-stats[i];q+=base[i]*x(row,i);}
    offset[row++]=-q;
   }
  }
  g.apply(add,del,false);
  if(j%500==0){Rcpp::Rcerr<<"RHEM control replay "<<j<<"/"<<events.size()<<"\n";checkUserInterrupt();}
 }
 return List::create(_["x"]=x,_["offset"]=offset,_["groups"]=groups);
}

// [[Rcpp::export]]
List rhem_objective(NumericMatrix x,NumericVector offset,NumericVector b,int m){
 int n=x.nrow(),p=x.ncol(),groups=n/m;
 Vec gradient(p),lp(m);
 double value=0.;
 for(int start=0;start<n;start+=m){
  for(int j=0;j<m;++j)lp[j]=offset[start+j];
  for(int v=0;v<p;++v)for(int j=0;j<m;++j)lp[j]+=x(start+j,v)*b[v];
  double mx=*std::max_element(lp.begin(),lp.end()),z=0.;
  for(double& w:lp){w=std::exp(w-mx);z+=w;}
  value+=mx+std::log(z);
  for(int v=0;v<p;++v){
   double a=0.;
   for(int j=0;j<m;++j)a+=x(start+j,v)*lp[j];
   gradient[v]+=a/z;
  }
 }
 for(double& a:gradient)a/=groups;
 return List::create(_["value"]=value/groups,_["gradient"]=gradient);
}
// Compiled with the package's CRAN graph sampler.
// [[Rcpp::export]]
List scheduled_downstream_path(SEXP state, List records, NumericVector parameters,
                           NumericVector release, std::string law, double origin,
                           CharacterVector target_names, CharacterVector exposed_names,
                           bool observed=false, NumericVector rhem=NumericVector(), std::string target_major_name="", double eta=0., Nullable<List> recent_edits=R_NilValue) {
  CranGraph graph(*XPtr<CranGraph>(state));
  const Vec p=as<Vec>(parameters), rp=as<Vec>(release);
  const Vec b=as<Vec>(rhem);
  if(!b.empty() && b.size()!=12)stop("Invalid RHEM parameters");
  std::set<int> targets; for(auto name:target_names)targets.insert(graph.flookup.at(as<std::string>(name)));const int target_major=target_major_name.empty()?-1:graph.lookup.at(target_major_name);
  std::set<int> exposed, released;
  for(auto name:exposed_names)exposed.insert(graph.flookup.at(as<std::string>(name)));
  std::vector<double> migration_times, all_edit_times, new_major_times;
  std::vector<std::string> migration_families, new_major_families;
  size_t edits=0;
  std::vector<double> migration_updates, qualifying_migrations;
  std::set<std::pair<int,int>> edit_history;
  std::set<int> migrated;
  if(recent_edits.isNotNull()){
    List history(recent_edits); IntegerVector hours=history["recent_hours"];
    CharacterVector families=history["recent_families"];
    if(hours.size()!=families.size())stop("Misaligned upstream edit history");
    for(int i=0;i<hours.size();++i)
      edit_history.emplace(hours[i],graph.flookup.at(as<std::string>(families[i])));
  }
  for(List row:records){
    // Empty edit matrices keep the simulation schedule separate from outcomes.
    Release record(row);
    const int hour=std::llround(24*record.time);
    Vec tilt;
    if(eta!=0. && !observed && b.empty()){
      edit_history.erase(edit_history.begin(),edit_history.lower_bound({hour-168,0}));
      tilt.resize(graph.fn.size());
      for(auto edit:edit_history)if(edit.first<hour)
        for(int family:graph.fi[edit.second])++tilt[family];
      for(double& count:tilt)count=eta*std::log1p(count);
    }
    Edges add, del;
    if(observed){
      record.add_births(graph);
      add=record.edges(graph,record.add);
      del=record.edges(graph,record.del);
    }else if(!b.empty()){
      if(record.add.nrow() || record.del.nrow())stop("Observed edits supplied to simulation");
      const Ints sizes=as<Ints>(row["sizes"]);
      if(sizes.size()!=size_t(record.sources.size()))stop("Invalid observed edit counts");
      const int old_n=graph.names.size();
      record.add_births(graph);
      for(int line=0;line<record.sources.size();++line){
        const int u=graph.lookup.at(as<std::string>(record.sources[line]));
        const int k=sizes[line];
        if(k==0 && u>=old_n)continue;
        if(k<=0)stop("Invalid edit count for a scheduled line");
        const Risk risk(graph,u,old_n);
        const Ints edits=rhem_law(risk,risk.logits(graph,record.time,b),
                                  k,b[10],b[11]).sample(risk);
        if(edits.size()!=size_t(k))stop("RHEM draw has wrong edit count");
        for(int v:edits)(risk.deletion[v]?del:add).emplace(u,v);
      }
    }else if(row.containsElementNamed("sizes")){
      if(record.add.nrow() || record.del.nrow())stop("Observed edits supplied to simulation");
      const Ints sizes=as<Ints>(row["sizes"]);
      if(sizes.size()!=size_t(record.sources.size()) || p.size()!=22)
        stop("Invalid count-conditioned CS-pair inputs");
      const int old_n=graph.names.size(),old_f=graph.fn.size();
      auto component=release_prior(graph,record,rp,tilt);
      record.add_births(graph);
      std::vector<Risk> risks;
      std::vector<std::array<CSCondition,2>> laws;
      for(int line=0;line<record.sources.size();++line){
        const int u=graph.lookup.at(as<std::string>(record.sources[line]));
        const int k=sizes[line];
        if(k<0 || (k==0 && u<old_n))stop("Invalid edit count for a scheduled line");
        const int kind=u<old_n?0:graph.family[u]>=old_f?1:2;
        risks.emplace_back(graph,u,old_n);
        const Risk& risk=risks.back();
        const auto rates=cs_rates(graph,risk,p);
        laws.push_back({cs_law(risk,rates,p,kind,0,k),cs_law(risk,rates,p,kind,1,k)});
        for(int c=0;c<2;++c)component[c]+=laws.back()[c].log_count;
      }
      const int c=R::runif(0,1)<logistic(component[1]-component[0])?1:0;
      for(size_t line=0;line<risks.size();++line)if(sizes[line]>0){
        const Risk& risk=risks[line];
        const Ints edits=laws[line][c].law.sample(risk);
        if(edits.size()!=size_t(sizes[line]))stop("CS-pair draw has wrong edit count");
        for(int v:edits)(risk.deletion[v]?del:add).emplace(risk.source,v);
      }
    }else{
      if(record.add.nrow() || record.del.nrow())stop("Observed edits supplied to simulation");
      const auto log_weights=release_prior(graph,record,rp,tilt);
      const int component=R::runif(0,1)<logistic(log_weights[1]-log_weights[0])?2:1;
      auto update=graph.draw(record.time,law,p,rp,component,
                             record.births,record.clocks,record.sources);
      add=std::move(update.add);
      del=std::move(update.del);
    }
    for(auto name:record.sources){
      const int family=graph.family[graph.lookup.at(as<std::string>(name))];
      if(exposed.count(family))released.insert(family);
    }
    std::set<int> edited, targeted, new_major;
    for(const Edges* changes:{&add,&del})for(auto e:*changes){
      int family=graph.family[e.first];
      if(exposed.count(family)){
        edited.insert(family);
        if(targets.count(graph.family[e.second]))targeted.insert(family);
        if(e.second==target_major && changes==&add)new_major.insert(family);
      }
    }
    for(int family:edited)all_edit_times.push_back(record.time-origin);
    for(int family:targeted){
      migration_times.push_back(record.time-origin);
      migration_families.push_back(graph.fnames[family]);
    }
    for(int family:new_major){
      new_major_times.push_back(record.time-origin);
      new_major_families.push_back(graph.fnames[family]);
    }
    edits+=add.size()+del.size();
    bool migration=false;
    for(auto a:add)for(auto d:del)if(d.first==a.first &&
        graph.family[d.second]==graph.family[a.second] && graph.major[d.second]<graph.major[a.second]){
      migration=true;
      const int source=graph.family[a.first];
      if(a.second==target_major && exposed.count(source) && migrated.insert(source).second)
        qualifying_migrations.push_back(record.time-origin);
    }
    if(migration)migration_updates.push_back(record.time-origin);
    if(eta!=0. && !observed && b.empty())
      for(const Edges* changes:{&add,&del})for(auto e:*changes)edit_history.emplace(hour,graph.family[e.first]);
    graph.apply(add,del,!observed && b.empty());
  }
  return List::create(_["time"]=migration_times,_["family"]=migration_families,
    _["any_edit_time"]=all_edit_times,_["new_major_time"]=new_major_times,_["new_major_family"]=new_major_families,_["migration_updates"]=migration_updates,_["qualifying_migrations"]=qualifying_migrations,_["released"]=released.size(),_["edits"]=edits,_["events"]=records.size());
}
