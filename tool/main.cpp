#include <algorithm>
#include <cctype>
#include <cstdio>
#include <stdexcept>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <omp.h>
using namespace std;
static void trimMemory(){
#if defined(__GLIBC__)
 malloc_trim(0);
#endif
}
static double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
static double clip(double x,double a,double b){return max(a,min(b,x));}
static constexpr double MINBL=1e-6, MAXBL=8.;
static unordered_map<string,vector<string>> expandedNames;
struct Alignment {
 int n=0,L=0,S=4;bool variable=false; vector<string> names,seq; vector<vector<uint8_t>> x;
 Alignment(const string &path){
  ifstream in(path); if(!in)throw runtime_error("Cannot open alignment"); string l;
  while(getline(in,l)){if(!l.empty()&&l.back()=='\r')l.pop_back(); if(l.empty())continue;
   if(l[0]=='>'){string name=l.substr(1);size_t begin=name.find_first_not_of(" \t");if(begin==string::npos)throw runtime_error("Empty FASTA identifier");name=name.substr(begin);size_t stop=name.find_first_of(" \t");if(stop!=string::npos)name.resize(stop);names.push_back(name);seq.push_back("");}else{if(seq.empty())throw runtime_error("Invalid FASTA");for(char c:l)if(!isspace((unsigned char)c))seq.back()+=toupper((unsigned char)c);}}
  n=seq.size();if(n<2)throw runtime_error("Need at least two sequences");L=seq[0].size();
  long dna=0,aa=0;for(auto&s:seq){if((int)s.size()!=L)throw runtime_error("Unequal sequence lengths");for(char c:s)if(string("ACGTUNX*-?.").find(c)==string::npos){if(string("RYSWKMBDHV").find(c)==string::npos)aa++;else dna++;}}
  // An appreciable number of amino-acid-specific characters identifies proteins.
  if(aa>0)S=20;
  string alphabet=S==4?"ACGT":"ARNDCQEGHILKMFPSTWYV";
  x.resize(n,vector<uint8_t>(L,255));for(int i=0;i<n;i++)for(int p=0;p<L;p++){char c=seq[i][p];if(S==4&&c=='U')c='T';size_t k=alphabet.find(c);if(k!=string::npos)x[i][p]=k;}
  unordered_set<string>identifiers;for(auto&name:names)if(!identifiers.insert(name).second)throw runtime_error("Duplicate FASTA identifier: "+name);
  for(int p=0;p<L;p++){uint32_t states=0;for(int i=0;i<n;i++)if(x[i][p]<S)states|=1u<<x[i][p];if(states&(states-1)){variable=true;break;}}
  expandedNames.clear();
  if(variable){unordered_map<string,int>seen;vector<string>nn,ss;vector<vector<uint8_t>>xx;int original=n;
   for(int i=0;i<n;i++){string key((const char*)x[i].data(),L);auto it=seen.find(key);if(it==seen.end()){int j=nn.size();seen.emplace(move(key),j);nn.push_back(names[i]);ss.push_back(move(seq[i]));xx.push_back(move(x[i]));expandedNames[names[i]]={names[i]};}else expandedNames[nn[it->second]].push_back(names[i]);}
   names=move(nn);seq=move(ss);x=move(xx);n=names.size();if(n<original)cerr<<"Collapsed "<<original-n<<" identical sequences; zero-length binary expansions preserve every identifier.\n";
  }
  cerr<<"Alignment: "<<n<<" taxa, "<<L<<" sites, "<<S<<" states\n";
 }
};
// Regularized incomplete gamma, and conditional means of equiprobable bins.
static double gammap(double a,double x){
 if(x<=0)return 0;double fac=exp(a*log(x)-x-lgamma(a));
 if(x<a+1){double del=1/a,sum=del;for(int k=1;k<1000;k++){del*=x/(a+k);sum+=del;if(abs(del)<abs(sum)*1e-14)break;}return clip(sum*fac,0.,1.);}
 double b=x+1-a,c=1e300,d=1/b,h=d;
 for(int k=1;k<1000;k++){double an=-k*(k-a);b+=2;d=an*d+b;if(abs(d)<1e-300)d=1e-300;c=b+an/c;if(abs(c)<1e-300)c=1e-300;d=1/d;double q=d*c;h*=q;if(abs(q-1)<1e-14)break;}
 return clip(1-fac*h,0.,1.);
}
static array<double,4> gamma4(double a){array<double,4> r;double old=0;for(int k=1;k<=4;k++){double v=1;if(k<4){double lo=0,hi=max(1.,a);while(gammap(a,hi)<k*.25)hi*=2;for(int j=0;j<70;j++){double m=(lo+hi)*.5;if(gammap(a,m)<k*.25)lo=m;else hi=m;}v=gammap(a+1,(lo+hi)*.5);}r[k-1]=max(1e-8,4*(v-old));old=v;}return r;}
struct Model{
 int S;vector<double> pi,ex,U,lam;array<double,4> rates;double alpha=.7,meanRate=1.;
 Model(Alignment&a):S(a.S),pi(S,1.),ex(S*S,1.),U(S*S),lam(S){
  fill(pi.begin(),pi.end(),.5);for(auto&row:a.x)for(auto c:row)if(c<S)pi[c]++;double sm=accumulate(pi.begin(),pi.end(),0.);for(auto&v:pi)v/=sm;
  if(S==4){ex[0*S+2]=ex[2*S+0]=3.;ex[1*S+3]=ex[3*S+1]=3.;}
  else{
   const char* lg=R"LG(
0.425093
0.276818 0.751878
0.395144 0.123954 5.076149
2.489084 0.534551 0.528768 0.062556
0.969894 2.807908 1.695752 0.523386 0.084808
1.038545 0.363970 0.541712 5.243870 0.003499 4.128591
2.066040 0.390192 1.437645 0.844926 0.569265 0.267959 0.348847
0.358858 2.426601 4.509238 0.927114 0.640543 4.813505 0.423881 0.311484
0.149830 0.126991 0.191503 0.010690 0.320627 0.072854 0.044265 0.008705 0.108882
0.395337 0.301848 0.068427 0.015076 0.594007 0.582457 0.069673 0.044261 0.366317 4.145067
0.536518 6.326067 2.145078 0.282959 0.013266 3.234294 1.807177 0.296636 0.697264 0.159069 0.137500
1.124035 0.484133 0.371004 0.025548 0.893680 1.672569 0.173735 0.139538 0.442472 4.273607 6.312358 0.656604
0.253701 0.052722 0.089525 0.017416 1.105251 0.035855 0.018811 0.089586 0.682139 1.112727 2.592692 0.023918 1.798853
1.177651 0.332533 0.161787 0.394456 0.075382 0.624294 0.419409 0.196961 0.508851 0.078281 0.249060 0.390322 0.099849 0.094464
4.727182 0.858151 4.008358 1.240275 2.784478 1.223828 0.611973 1.739990 0.990012 0.064105 0.182287 0.748683 0.346960 0.361819 1.338132
2.139501 0.578987 2.000679 0.425860 1.143480 1.080136 0.604545 0.129836 0.584262 1.033739 0.302936 1.136863 2.020366 0.165001 0.571468 6.472279
0.180717 0.593607 0.045376 0.029890 0.670128 0.236199 0.077852 0.268491 0.597054 0.111660 0.619632 0.049906 0.696175 2.457121 0.095131 0.248862 0.140825
0.218959 0.314440 0.612025 0.135107 1.165532 0.257336 0.120037 0.054679 5.306834 0.232523 0.299648 0.131932 0.481306 7.803902 0.089613 0.400547 0.245841 3.151815
2.547870 0.170887 0.083688 0.037967 1.959291 0.210332 0.245034 0.076701 0.119013 10.649107 1.702745 0.185202 1.898718 0.654683 0.296501 0.098369 2.188158 0.189510 0.249313
)LG";
   istringstream is(lg);for(int i=1;i<S;i++)for(int j=0;j<i;j++){double v;is>>v;ex[i*S+j]=ex[j*S+i]=v;}
   double f[]={.079066,.055941,.041977,.053052,.012937,.040767,.071586,.057337,.022355,.062157,.099081,.064600,.022951,.042302,.044040,.061197,.053287,.012066,.034155,.069147};
   // Published LG equilibrium frequencies, rather than fitting composition to incomplete supermatrices.
   for(int i=0;i<S;i++)pi[i]=f[i];sm=accumulate(pi.begin(),pi.end(),0.);for(auto&v:pi)v/=sm;
  }
  update();
 }
 void update(){
  rates=gamma4(alpha);vector<double> A(S*S,0);double mean=0;
  for(int i=0;i<S;i++){double row=0;for(int j=0;j<S;j++)if(i!=j){A[i*S+j]=ex[i*S+j]*sqrt(pi[i]*pi[j]);row+=ex[i*S+j]*pi[j];}A[i*S+i]=-row;mean+=pi[i]*row;}
  meanRate=mean;for(auto&v:A)v/=mean;fill(U.begin(),U.end(),0.);for(int i=0;i<S;i++)U[i*S+i]=1;
  for(int it=0;it<100*S*S;it++){
   int p=0,q=1;double big=0;for(int i=0;i<S;i++)for(int j=i+1;j<S;j++)if(abs(A[i*S+j])>big){big=abs(A[i*S+j]);p=i;q=j;}if(big<1e-13)break;
   double angle=.5*atan2(2*A[p*S+q],A[q*S+q]-A[p*S+p]),c=cos(angle),s=sin(angle);
   double app=A[p*S+p],aqq=A[q*S+q],apq=A[p*S+q];
   A[p*S+p]=c*c*app-2*s*c*apq+s*s*aqq;A[q*S+q]=s*s*app+2*s*c*apq+c*c*aqq;A[p*S+q]=A[q*S+p]=0;
   for(int k=0;k<S;k++)if(k!=p&&k!=q){double kp=A[k*S+p],kq=A[k*S+q];A[k*S+p]=A[p*S+k]=c*kp-s*kq;A[k*S+q]=A[q*S+k]=s*kp+c*kq;}
   for(int k=0;k<S;k++){double kp=U[k*S+p],kq=U[k*S+q];U[k*S+p]=c*kp-s*kq;U[k*S+q]=s*kp+c*kq;}
  }
  for(int i=0;i<S;i++)lam[i]=min(0.,A[i*S+i]);
 }
 vector<float> matrix(double t){vector<float>P(4*S*S);double eigenExp[80];for(int k=0;k<4;k++)for(int e=0;e<S;e++)eigenExp[k*S+e]=exp(lam[e]*t*rates[k]);for(int k=0;k<4;k++)for(int i=0;i<S;i++)for(int j=0;j<S;j++){double p=0;for(int e=0;e<S;e++)p+=U[i*S+e]*U[j*S+e]*eigenExp[k*S+e];P[(k*S+i)*S+j]=max(0.,p*sqrt(pi[j]/pi[i]));}return P;}
};
struct Edge{int u,v;double t;};
struct Tree{
 int n;vector<array<int,3>> adj;vector<int> deg;vector<Edge> ed;
 Tree(int taxa):n(taxa),adj(2*taxa-2),deg(2*taxa-2,0){}
 int other(int e,int u)const{return ed[e].u==u?ed[e].v:ed[e].u;}
 int dir(int e,int from)const{return 2*e+(ed[e].u==from?0:1);}
 int add(int u,int v,double t){int e=ed.size();ed.push_back({u,v,clip(t,MINBL,MAXBL)});adj[u][deg[u]++]=e;adj[v][deg[v]++]=e;return e;}
 void swapSub(int b,int c,int u,int v){
  for(int k=0;k<deg[u];k++)if(adj[u][k]==b){adj[u][k]=c;break;}
  for(int k=0;k<deg[v];k++)if(adj[v][k]==c){adj[v][k]=b;break;}
  if(ed[b].u==u)ed[b].u=v;else ed[b].v=v;
  if(ed[c].u==v)ed[c].u=u;else ed[c].v=u;
 }
 void rewire(const vector<pair<int,Edge>>& changes){
  for(auto &kv:changes){int e=kv.first;for(int u:{ed[e].u,ed[e].v}){for(int k=0;k<deg[u];k++)if(adj[u][k]==e){adj[u][k]=adj[u][--deg[u]];break;}}}
  for(auto &kv:changes){int e=kv.first;ed[e]=kv.second;for(int u:{ed[e].u,ed[e].v})adj[u][deg[u]++]=e;}
 }
 void write(const string&path,const vector<string>&names)const{
  ofstream f(path+".tmp");f<<setprecision(8);
  auto name=[&](const string&s){f<<'\'';for(char c:s){f<<c;if(c=='\'')f<<'\'';}f<<'\'';};
  function<void(const vector<string>&,int,int)>group=[&](const vector<string>&g,int begin,int end){if(end-begin==1){name(g[begin]);return;}int mid=(begin+end)/2;f<<'(';group(g,begin,mid);f<<":0,";group(g,mid,end);f<<":0)";};
  function<void(int,int)> rec=[&](int u,int par){if(u<n){auto it=expandedNames.find(names[u]);if(it!=expandedNames.end()&&it->second.size()>1)group(it->second,0,it->second.size());else name(names[u]);}else{f<<'(';bool first=true;for(int k=0;k<deg[u];k++){int e=adj[u][k],v=other(e,u);if(v==par)continue;if(!first)f<<',';first=false;rec(v,u);f<<':'<<max(0.,ed[e].t);}f<<')';}};
  if(n==2){f<<'(';rec(0,-1);f<<':'<<ed[0].t*.5<<',';rec(1,-1);f<<':'<<ed[0].t*.5<<");\n";}else{rec(n,-1);f<<";\n";}f.close();if(rename((path+".tmp").c_str(),path.c_str()))throw runtime_error("Cannot write output");
 }
 vector<int> edgeOrder(int root=-1)const{if(n==2)return {0};if(root<0)root=n;vector<int>ret;function<void(int,int)>rec=[&](int u,int p){for(int k=0;k<deg[u];k++){int e=adj[u][k],v=other(e,u);if(v==p)continue;rec(v,u);ret.push_back(e);}};rec(root,-1);return ret;}
};
Tree constantTree(int n){Tree t(n);if(n==2)t.add(0,1,MINBL);else{vector<int>active(n);iota(active.begin(),active.end(),0);int next=n;while(active.size()>3){vector<int>level;int count=active.size();size_t i=0;while(i+1<active.size()&&count>3){t.add(next,active[i],MINBL);t.add(next,active[i+1],MINBL);level.push_back(next++);i+=2;count--;}for(;i<active.size();i++)level.push_back(active[i]);active=move(level);}for(int u:active)t.add(next,u,MINBL);}for(auto&e:t.ed)e.t=0.;return t;}

vector<float> distances(Alignment&a,Model&m,int cap,bool discrete=false,vector<float>*variance=nullptr){
 int n=a.n,S=a.S;vector<int> sites;int take=min(a.L,cap);for(int i=0;i<take;i++)sites.push_back((long long)i*a.L/take);
 vector<vector<uint8_t>> x(n,vector<uint8_t>(take));for(int i=0;i<n;i++)for(int j=0;j<take;j++)x[i][j]=a.x[i][sites[j]];
 const int G=151;vector<double>grid(G);vector<float>logs((size_t)G*S*S);
 for(int g=0;g<G;g++){
  grid[g]=g==0?1e-6:exp(log(.00001)+(g-1)*(log(12.)-log(.00001))/(G-2));
  for(int i=0;i<S;i++)for(int j=0;j<S;j++){double p=0;for(int k=0;k<S;k++){double f=0;if(discrete){for(int c=0;c<4;c++)f+=.25*exp(m.lam[k]*grid[g]*m.rates[c]);}else f=pow(1-m.lam[k]*grid[g]/m.alpha,-m.alpha);p+=m.U[i*S+k]*m.U[j*S+k]*f;}p*=sqrt(m.pi[j]/m.pi[i]);logs[((size_t)g*S+i)*S+j]=log(max(p,1e-30));}
 }
 vector<float>D((size_t)n*n,0);if(variance)variance->assign((size_t)n*n,0);double start=now();
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<n;i++){
  vector<int>cnt(S*S);vector<pair<int,int>>nz;
  for(int j=0;j<i;j++){
   fill(cnt.begin(),cnt.end(),0);int nobs=0,ndiff=0;
   for(int p=0;p<take;p++){int u=x[i][p],v=x[j][p];if(u<S&&v<S){cnt[u*S+v]++;nobs++;ndiff+=u!=v;}}
   double d=3.;if(nobs&&ndiff){nz.clear();for(int k=0;k<S*S;k++)if(cnt[k])nz.push_back({k,cnt[k]});
    auto score=[&](int g){double f=0;const float*l=logs.data()+(size_t)g*S*S;for(auto kv:nz)f+=kv.second*l[kv.first];return f;};
    int lo=0,hi=G-1;while(hi-lo>2){int mid=(lo+hi)/2;if(score(mid)<score(mid+1))lo=mid;else hi=mid+1;}
    int best=lo;double bs=score(lo);for(int g=lo+1;g<=hi;g++){double v=score(g);if(v>bs){best=g;bs=v;}}
    d=grid[best];if(best>1&&best<G-1){double y1=score(best-1),y3=score(best+1),curv=y1-2*bs+y3;if(curv<0){double dx=clip(.5*(y1-y3)/curv,-.5,.5);d*=exp(dx*(log(grid[best+1])-log(grid[best])));}}
   }else if(nobs)d=MINBL;
   D[(size_t)i*n+j]=D[(size_t)j*n+i]=d;
   if(variance)(*variance)[(size_t)i*n+j]=(*variance)[(size_t)j*n+i]=d*take/max(1,nobs);
  }
 }
 cerr<<"Pair distances: "<<now()-start<<" s, "<<take<<" sites\n";return D;
}
vector<vector<int>> nearestLists(const vector<float>&D,int n,int k=24){
 k=min(k,n-1);vector<vector<int>>ret(n);
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++){vector<int>ids;ids.reserve(n-1);for(int j=0;j<n;j++)if(j!=i)ids.push_back(j);auto cmp=[&](int a,int b){return D[(size_t)i*n+a]<D[(size_t)i*n+b];};if(k<n-1)nth_element(ids.begin(),ids.begin()+k,ids.end(),cmp);ids.resize(k);sort(ids.begin(),ids.end(),cmp);ret[i]=move(ids);}
 return ret;
}

Tree neighborJoin(vector<float> D,int n,vector<float> V={}){
 Tree T(n);if(n==2){T.add(0,1,D[1]);return T;}
 if(V.empty())V=D;vector<int>active(n),node(n);iota(active.begin(),active.end(),0);iota(node.begin(),node.end(),0);vector<double>sum(n);
 #pragma omp parallel for
 for(int i=0;i<n;i++){double s=0;for(int j=0;j<n;j++)s+=D[(size_t)i*n+j];sum[i]=s;}
 mt19937 rng(12379);int next=n;double start=now();
 while(active.size()>3){int z=active.size(),a=-1,b=-1;double best=1e100;
  if(z<=1600){
   #pragma omp parallel
   {int ba=-1,bb=-1;double bv=1e100;
    #pragma omp for schedule(static)
    for(int ii=0;ii<z;ii++){int i=active[ii];for(int jj=0;jj<ii;jj++){int j=active[jj];double q=D[(size_t)i*n+j]-(sum[i]+sum[j])/(z-2);if(q<bv){bv=q;ba=i;bb=j;}}}
    #pragma omp critical
    {if(bv<best){best=bv;a=ba;b=bb;}}
   }
  }else{
   a=active[rng()%z];int prev=-1;
   for(int it=0;it<30;it++){b=-1;best=1e100;for(int j:active)if(j!=a){double q=D[(size_t)a*n+j]-(sum[a]+sum[j])/(z-2);if(q<best){best=q;b=j;}}if(b==prev||it==29)break;prev=a;a=b;}
  }
  double dab=D[(size_t)a*n+b],la=.5*(dab+(sum[a]-sum[b])/(z-2)),lb=dab-la;
  if(la<MINBL){la=MINBL;lb=max(MINBL,dab-la);}if(lb<MINBL){lb=MINBL;la=max(MINBL,dab-lb);}
  T.add(next,node[a],la);T.add(next,node[b],lb);
  double vab=V[(size_t)a*n+b],lambda=.5,vd=0;
  for(int k:active)if(k!=a&&k!=b)vd+=V[(size_t)b*n+k]-V[(size_t)a*n+k];if(vab>1e-12)lambda=clip(.5+vd/(2*(z-2)*vab),0.,1.);
  double newsum=0;
  for(int k:active)if(k!=a&&k!=b){double da=D[(size_t)a*n+k],db=D[(size_t)b*n+k];double d=max(0.,lambda*(da-la)+(1-lambda)*(db-lb));sum[k]+=d-da-db;D[(size_t)a*n+k]=D[(size_t)k*n+a]=d;newsum+=d;double v=lambda*V[(size_t)a*n+k]+(1-lambda)*V[(size_t)b*n+k]-lambda*(1-lambda)*vab;V[(size_t)a*n+k]=V[(size_t)k*n+a]=max(1e-8,v);}
  sum[a]=newsum;node[a]=next++;active.erase(find(active.begin(),active.end(),b));
 }
 int a=active[0],b=active[1],c=active[2];double ab=D[(size_t)a*n+b],ac=D[(size_t)a*n+c],bc=D[(size_t)b*n+c];T.add(next,node[a],(ab+ac-bc)*.5);T.add(next,node[b],(ab+bc-ac)*.5);T.add(next,node[c],(ac+bc-ab)*.5);
 cerr<<"BIONJ: "<<now()-start<<" s\n";return T;
}
struct Patterns{
 int P,N,S,blockSize=128;bool fixed=false;vector<vector<uint8_t>>x;vector<double>w;vector<uint8_t>rateClass;vector<int>sourceColumns,columnPattern;
 Patterns(Alignment&a,int cap,int offset=-1,bool quiet=false,const vector<uint8_t>*rates=nullptr,int blockWidth=128):N(a.n),S(a.S),blockSize(blockWidth),fixed(rates!=nullptr){
  int take=min(cap,a.L-(offset<0?0:offset));unordered_map<string,int>seen;vector<int>cols;vector<double>counts;
  for(int j=0;j<take;j++){int col=offset<0?((long long)j*a.L/take+(long long)(-1-offset)*max(1,a.L/take)/3)%a.L:offset+j;sourceColumns.push_back(col);string key;key.resize(N);int known=0;for(int i=0;i<N;i++){key[i]=a.x[i][col];known+=a.x[i][col]<S;}if(!known){columnPattern.push_back(-1);continue;}if(fixed)key+=char((*rates)[col]);auto it=seen.find(key);if(it!=seen.end()){counts[it->second]++;columnPattern.push_back(it->second);}else{int k=cols.size();seen.emplace(move(key),k);cols.push_back(col);counts.push_back(1);columnPattern.push_back(k);}}
  int raw=cols.size();vector<int>order(raw),where(raw);iota(order.begin(),order.end(),0);P=(raw+7)/8*8;
  if(fixed){stable_sort(order.begin(),order.end(),[&](int i,int j){return (*rates)[cols[i]]<(*rates)[cols[j]];});P=0;for(int k=0;k<4;k++){int count=0;for(int i:order)count+=(*rates)[cols[i]]==k;P+=(count+blockSize-1)/blockSize*blockSize;}}
  x.resize(N,vector<uint8_t>(P,255));w.resize(P,0.);rateClass.resize(P,0);int pos=0,last=0;
  for(int i:order){int cat=fixed?(*rates)[cols[i]]:0;if(fixed&&cat!=last){int end=(pos+blockSize-1)/blockSize*blockSize;for(int p=pos;p<end;p++)rateClass[p]=last;pos=end;last=cat;}where[i]=pos;for(int tax=0;tax<N;tax++)x[tax][pos]=a.x[tax][cols[i]];w[pos]=counts[i];rateClass[pos]=cat;pos++;}
  if(fixed)for(int p=pos;p<P;p++)rateClass[p]=last;for(auto&v:columnPattern)if(v>=0)v=where[v];
  if(!quiet)cerr<<"Likelihood: "<<take<<" sites, "<<raw<<" patterns"<<(fixed?", assigned gamma categories":"")<<"\n";
 }
};
// Directional messages store [category][state][site], with independent log scales.
struct Message{vector<float>v;vector<double>sc;bool valid=false;Message(int P,int S,int K=4):v((size_t)K*S*P),sc((size_t)K*P){}};
struct Raw{vector<float>v;vector<double>sc;Raw(int P,int S,int K=4):v((size_t)K*S*P),sc((size_t)K*P){}};
struct Coeff{vector<double>z,siteOffset;double offset=0;Coeff(int P,int S,int K=4):z((size_t)K*S*P),siteOffset(P){}};
struct Eval{double ll,d1,d2;};
struct Likelihood{
 Tree&T;Model&M;Patterns&Ptn;int S,P,K;vector<unique_ptr<Message>> msg;vector<vector<float>>mat;vector<double>trans;double deadline=1e100;const vector<vector<int>>*near=nullptr;Likelihood*peer=nullptr;vector<int>sprOrder;size_t sprCursor=0;
 Likelihood(Tree&t,Model&m,Patterns&p):T(t),M(m),Ptn(p),S(m.S),P(p.P),K(p.fixed?1:4),msg(2*t.ed.size()),mat(t.ed.size()){resetModel();}
 void resetModel(){trans.resize(S*S);for(int e=0;e<S;e++)for(int i=0;i<S;i++)trans[e*S+i]=M.U[i*S+e]*sqrt(M.pi[i]);for(int e=0;e<(int)T.ed.size();e++)mat[e]=M.matrix(T.ed[e].t);for(auto&p:msg)if(p)p->valid=false;}
 void invalidateDir(int d){int e=d/2;int source=d%2?T.ed[e].v:T.ed[e].u;int target=T.other(e,source);if(!msg[d]||!msg[d]->valid)return;msg[d]->valid=false;for(int k=0;k<T.deg[target];k++){int f=T.adj[target][k];if(f!=e)invalidateDir(T.dir(f,target));}}
 void changed(int e){invalidateDir(2*e);invalidateDir(2*e+1);mat[e]=M.matrix(T.ed[e].t);if(peer){peer->invalidateDir(2*e);peer->invalidateDir(2*e+1);peer->mat[e]=mat[e];}}
 void length(int e,double t){if(abs(T.ed[e].t-t)<1e-12)return;T.ed[e].t=clip(t,MINBL,MAXBL);changed(e);}
 Message&ensure(int d){
  if(!msg[d])msg[d]=make_unique<Message>(P,S,K);Message&o=*msg[d];if(o.valid)return o;
  int e=d/2,u=d%2?T.ed[e].v:T.ed[e].u;
  if(u<T.n){
   const auto&obs=Ptn.x[u];const int B=Ptn.blockSize;int blocks=(P+B-1)/B;
   #pragma omp parallel for schedule(static) num_threads(min(4,omp_get_max_threads())) if(P*S>20000)
   for(int bl=0;bl<K*blocks;bl++){int k=bl/blocks,lo=(bl%blocks)*B,bs=min(B,P-lo),rc=K==1?Ptn.rateClass[lo]:k;for(int i=0;i<S;i++){float*out=o.v.data()+(size_t)(k*S+i)*P+lo;const float*row=mat[e].data()+(rc*S+i)*S;for(int p=0;p<bs;p++)out[p]=obs[lo+p]<S?row[obs[lo+p]]:1.;}fill(o.sc.begin()+(size_t)k*P+lo,o.sc.begin()+(size_t)k*P+lo+bs,0.);}
  }else{
   int f[2],z=0;for(int j=0;j<T.deg[u];j++)if(T.adj[u][j]!=e)f[z++]=T.adj[u][j];
   Message&a=ensure(T.dir(f[0],T.other(f[0],u)));Message&b=ensure(T.dir(f[1],T.other(f[1],u)));
   const int B=Ptn.blockSize;int blocks=(P+B-1)/B;
   #pragma omp parallel for schedule(static) num_threads(min(4,omp_get_max_threads())) if(P*S>20000)
   for(int block=0;block<K*blocks;block++){int k=block/blocks,lo=(block%blocks)*B,bs=min(B,P-lo);int rc=K==1?Ptn.rateClass[lo]:k;float prod[20][128];
    for(int j=0;j<S;j++){const float*av=a.v.data()+(size_t)(k*S+j)*P+lo,*bv=b.v.data()+(size_t)(k*S+j)*P+lo;for(int p=0;p<bs;p++)prod[j][p]=av[p]*bv[p];}
    float norm[128]={0};for(int i=0;i<S;i++){float*out=o.v.data()+(size_t)(k*S+i)*P+lo;fill(out,out+bs,0.);for(int j=0;j<S;j++){float v=mat[e][(rc*S+i)*S+j];for(int p=0;p<bs;p++)out[p]+=v*prod[j][p];}for(int p=0;p<bs;p++)norm[p]=max(norm[p],out[p]);}
    for(int p=0;p<bs;p++){double v=max(1e-30f,norm[p]);o.sc[(size_t)k*P+lo+p]=a.sc[(size_t)k*P+lo+p]+b.sc[(size_t)k*P+lo+p]+log(v);norm[p]=1/v;}
    for(int i=0;i<S;i++){float*out=o.v.data()+(size_t)(k*S+i)*P+lo;for(int p=0;p<bs;p++)out[p]*=norm[p];}
   }
  }o.valid=true;return o;
 }
 Raw raw(int u,int except){
  Raw r(P,S,K);if(u<T.n){for(int k=0;k<K;k++)for(int i=0;i<S;i++){float*out=r.v.data()+(size_t)(k*S+i)*P;for(int p=0;p<P;p++)out[p]=Ptn.x[u][p]>=S||Ptn.x[u][p]==i?1.:0.;}return r;}
  int f[2],z=0;for(int j=0;j<T.deg[u];j++)if(T.adj[u][j]!=except)f[z++]=T.adj[u][j];Message&a=ensure(T.dir(f[0],T.other(f[0],u)));Message&b=ensure(T.dir(f[1],T.other(f[1],u)));
  #pragma omp parallel for schedule(static) num_threads(min(4,omp_get_max_threads())) if(P*S>20000)
  for(int k=0;k<K*S;k++){const float*av=a.v.data()+(size_t)k*P,*bv=b.v.data()+(size_t)k*P;float*out=r.v.data()+(size_t)k*P;for(int p=0;p<P;p++)out[p]=av[p]*bv[p];}
  for(size_t p=0;p<r.sc.size();p++)r.sc[p]=a.sc[p]+b.sc[p];return r;
 }
 Coeff coeff(const float*a,const float*b,const double*sa,const double*sb){
  Coeff c(P,S,K);vector<double>scale((size_t)K*P);double offset=0;
  #pragma omp parallel for reduction(+:offset) schedule(static) num_threads(min(4,omp_get_max_threads())) if(P>5000)
  for(int p=0;p<P;p++){double mx=-1e300;for(int k=0;k<K;k++)mx=max(mx,sa[(size_t)k*P+p]+sb[(size_t)k*P+p]);for(int k=0;k<K;k++)scale[(size_t)k*P+p]=exp(sa[(size_t)k*P+p]+sb[(size_t)k*P+p]-mx)/K;c.siteOffset[p]=mx;offset+=Ptn.w[p]*mx;}
  c.offset=offset;const int B=Ptn.blockSize;int blocks=(P+B-1)/B;
  #pragma omp parallel for schedule(static) num_threads(min(4,omp_get_max_threads())) if(P*S>20000)
  for(int bl=0;bl<K*blocks;bl++){int k=bl/blocks,lo=(bl%blocks)*B,bs=min(B,P-lo);for(int e=0;e<S;e++){double va[128]={0},vb[128]={0};for(int i=0;i<S;i++){double t=trans[e*S+i];const float*av=a+(size_t)(k*S+i)*P+lo,*bv=b+(size_t)(k*S+i)*P+lo;for(int p=0;p<bs;p++){va[p]+=t*av[p];vb[p]+=t*bv[p];}}double*out=c.z.data()+(size_t)(k*S+e)*P+lo;for(int p=0;p<bs;p++)out[p]=va[p]*vb[p]*scale[(size_t)k*P+lo+p];}}
  return c;
 }
 Coeff quartetCoeff(int e,int alt){
  int u=T.ed[e].u,v=T.ed[e].v,a[2],b[2],na=0,nb=0;for(int k=0;k<3;k++)if(T.adj[u][k]!=e)a[na++]=T.adj[u][k];for(int k=0;k<3;k++)if(T.adj[v][k]!=e)b[nb++]=T.adj[v][k];
  Message&A=ensure(T.dir(a[0],T.other(a[0],u))),&B=ensure(T.dir(a[1],T.other(a[1],u))),&C=ensure(T.dir(b[alt],T.other(b[alt],v))),&D=ensure(T.dir(b[1-alt],T.other(b[1-alt],v)));
  Raw x(P,S,K),y(P,S,K);for(size_t p=0;p<x.sc.size();p++){x.sc[p]=A.sc[p]+B.sc[p]+C.sc[p]+D.sc[p];y.sc[p]=0.;}
  for(size_t p=0;p<x.v.size();p++){x.v[p]=A.v[p]*C.v[p];y.v[p]=B.v[p]*D.v[p];}
  return coeff(x.v.data(),y.v.data(),x.sc.data(),y.sc.data());
 }
 Coeff edgeCoeff(int e){Raw a=raw(T.ed[e].u,e),b=raw(T.ed[e].v,e);return coeff(a.v.data(),b.v.data(),a.sc.data(),b.sc.data());}
 Eval eval(const Coeff&c,double t){
  double ex[80],d1[80],d2[80];for(int k=0;k<4;k++)for(int i=0;i<S;i++){int j=k*S+i;double l=M.lam[i]*M.rates[k];ex[j]=exp(l*t);d1[j]=ex[j]*l;d2[j]=d1[j]*l;}
  const int B=Ptn.blockSize;double ll=0,der=0,der2=0;int blocks=(P+B-1)/B;
  #pragma omp parallel for reduction(+:ll,der,der2) schedule(static) num_threads(min(4,omp_get_max_threads())) if(P*S>20000)
  for(int bl=0;bl<blocks;bl++){int lo=bl*B,bs=min(B,P-lo);double f[128]={0},df[128]={0},ddf[128]={0};for(int j=0;j<K*S;j++){int rc=K==1?Ptn.rateClass[lo]*S+j:j;const double*z=c.z.data()+(size_t)j*P+lo;for(int p=0;p<bs;p++){f[p]+=z[p]*ex[rc];df[p]+=z[p]*d1[rc];ddf[p]+=z[p]*d2[rc];}}
   for(int p=0;p<bs;p++)if(Ptn.w[lo+p]){double v=max(f[p],1e-290),q=df[p]/v,w=Ptn.w[lo+p];ll+=w*log(v);der+=w*q;der2+=w*(ddf[p]/v-q*q);}
  }return {ll+c.offset,der,der2};
 }
 vector<double> siteLL(const Coeff&c,double t){
  vector<double>f(P,0.);double ex[80];for(int k=0;k<4;k++)for(int e=0;e<S;e++)ex[k*S+e]=exp(M.lam[e]*M.rates[k]*t);
  for(int lo=0;lo<P;lo+=Ptn.blockSize){int bs=min(Ptn.blockSize,P-lo);for(int k=0;k<K;k++)for(int e=0;e<S;e++){double v=ex[(K==1?Ptn.rateClass[lo]:k)*S+e];const double*z=c.z.data()+(size_t)(k*S+e)*P+lo;for(int p=0;p<bs;p++)f[lo+p]+=v*z[p];}}
  for(int p=0;p<P;p++)f[p]=log(max(1e-290,f[p]))+c.siteOffset[p];return f;
 }
 vector<array<double,4>> categoryPosteriors(){
  int edge=T.adj[0][0];auto c=edgeCoeff(edge);vector<double>likes((size_t)4*P);vector<array<double,4>>ret(P);
  for(int k=0;k<4;k++)for(int e=0;e<S;e++){double ex=exp(M.lam[e]*M.rates[k]*T.ed[edge].t);const double*z=c.z.data()+(size_t)(k*S+e)*P;for(int p=0;p<P;p++)likes[(size_t)k*P+p]+=ex*z[p];}
  for(int p=0;p<P;p++){double total=0.;for(int k=0;k<4;k++){ret[p][k]=max(0.,likes[(size_t)k*P+p]);total+=ret[p][k];}if(total>0)for(int k=0;k<4;k++)ret[p][k]/=total;else ret[p]={1,0,0,0};}return ret;
 }
 void verify(){if(!getenv("TREEBUILD_VERIFY"))return;double old=logL();resetModel();double fresh=logL();cerr<<"Cache verification delta "<<setprecision(12)<<fresh-old<<"\n";if(abs(fresh-old)>max(.003,1e-8*abs(old)))throw runtime_error("Likelihood cache mismatch");}
 pair<double,double> optimize(const Coeff&c,double t,int nit=7){
  t=clip(t,MINBL,MAXBL);Eval v=eval(c,t);double best=v.ll,bt=t,lo=MINBL,hi=MAXBL;
  for(int j=0;j<nit;j++){
   if(v.d1>0)lo=t;else hi=t;
   if(abs(v.d1)<1e-4)break;
   double nt=v.d2<0?t-v.d1/v.d2:-1;
   if(nt<=lo||nt>=hi||abs(nt-t)>max(.5,2*t))nt=v.d1>0?min(hi,max(t*2,t+.05)):max(lo,t*.4);
   if(abs(nt-t)<1e-6)break;t=clip(nt,MINBL,MAXBL);v=eval(c,t);if(v.ll>best){best=v.ll;bt=t;}
  }
  if(bt<.003){Eval q=eval(c,MINBL);if(q.ll>best){best=q.ll;bt=MINBL;}}
  return {bt,best};
 }
 double logL(){int e=T.adj[0][0];auto c=edgeCoeff(e);return eval(c,T.ed[e].t).ll;}
 double optimizeEdge(int e,int nit=7){auto c=edgeCoeff(e);auto r=optimize(c,T.ed[e].t,nit);length(e,r.first);return r.second;}
 void branchPass(int passes=1){double start=now();for(int j=0;j<passes;j++){for(int e:T.edgeOrder()){if(now()>deadline)break;optimizeEdge(e);}}cerr<<"Branch pass: logL "<<setprecision(12)<<logL()<<", "<<now()-start<<" s\n";}
 void swapNNI(int e,int b,int c){int u=T.ed[e].u,v=T.ed[e].v;
  // Invalidate dependencies under the old adjacency, before changing endpoint orientation.
  for(int j=0;j<T.deg[u];j++)invalidateDir(T.dir(T.adj[u][j],u));for(int j=0;j<T.deg[v];j++)invalidateDir(T.dir(T.adj[v][j],v));
  if(peer){for(int j=0;j<T.deg[u];j++)peer->invalidateDir(T.dir(T.adj[u][j],u));for(int j=0;j<T.deg[v];j++)peer->invalidateDir(T.dir(T.adj[v][j],v));}
  // Side slots are tied to the endpoint field, so unchanged subtree messages remain valid.
  T.swapSub(b,c,u,v);
 }
 int nniPass(bool reverse=false,double cutoff=1e-4){
  int moves=0;double start=now();auto order=T.edgeOrder();if(reverse)std::reverse(order.begin(),order.end());
  for(int e:order){if(now()>deadline)break;int u=T.ed[e].u,v=T.ed[e].v;if(u<T.n||v<T.n)continue;
   int a[2],b[2],na=0,nb=0;for(int j=0;j<3;j++)if(T.adj[u][j]!=e)a[na++]=T.adj[u][j];for(int j=0;j<3;j++)if(T.adj[v][j]!=e)b[nb++]=T.adj[v][j];
   auto cur=edgeCoeff(e);auto base=optimize(cur,T.ed[e].t,6);length(e,base.first);double best=base.second;int which=-1;double bt=base.first;
   Message*A=&ensure(T.dir(a[0],T.other(a[0],u))),*B=&ensure(T.dir(a[1],T.other(a[1],u))),*C=&ensure(T.dir(b[0],T.other(b[0],v))),*D=&ensure(T.dir(b[1],T.other(b[1],v)));
   Raw x(P,S,K),y(P,S,K);for(size_t p=0;p<x.sc.size();p++){x.sc[p]=A->sc[p]+B->sc[p]+C->sc[p]+D->sc[p];y.sc[p]=0;}
   for(int alt=0;alt<2;alt++){
    auto left=alt?D:C,right=alt?C:D;
    #pragma omp parallel for schedule(static) num_threads(min(4,omp_get_max_threads())) if(P*S>20000)
    for(int k=0;k<K*S;k++){size_t off=(size_t)k*P;for(int p=0;p<P;p++){x.v[off+p]=A->v[off+p]*left->v[off+p];y.v[off+p]=B->v[off+p]*right->v[off+p];}}
    auto cf=coeff(x.v.data(),y.v.data(),x.sc.data(),y.sc.data());auto r=optimize(cf,max(.005,base.first),7);if(r.second>best+cutoff){which=alt;best=r.second;bt=r.first;}
   }
   if(which>=0){swapNNI(e,a[1],b[which]);length(e,bt);moves++;}
  }
  verify();cerr<<"NNI: "<<moves<<" moves, logL "<<setprecision(12)<<logL()<<", "<<now()-start<<" s\n";return moves;
 }

 int thoroughNNI(bool exhaustive=false){
  double start=now(),sites=accumulate(Ptn.w.begin(),Ptn.w.end(),0.);int moved=0,tested=0;
  for(int e:T.edgeOrder()){
   if(now()>deadline)break;int u=T.ed[e].u,v=T.ed[e].v;if(u<T.n||v<T.n)continue;int a[2],b[2],na=0,nb=0;for(int k=0;k<3;k++)if(T.adj[u][k]!=e)a[na++]=T.adj[u][k];for(int k=0;k<3;k++)if(T.adj[v][k]!=e)b[nb++]=T.adj[v][k];
   double base=optimizeEdge(e,6);array<int,5>edges={e,a[0],a[1],b[0],b[1]};array<double,5>old;for(int k=0;k<5;k++)old[k]=T.ed[edges[k]].t;
   for(int alt=0;alt<2;alt++){
    auto c=quartetCoeff(e,alt);auto rough=optimize(c,max(.005,T.ed[e].t),7);if(!exhaustive&&rough.second<base-max(8.,sites*.02))continue;tested++;
    swapNNI(e,a[1],b[alt]);length(e,rough.first);for(int k=1;k<5;k++)optimizeEdge(edges[k],6);double ll=optimizeEdge(e,7);
    if(ll>base-2.){for(int k=1;k<5;k++)optimizeEdge(edges[k],5);ll=optimizeEdge(e,6);}
    if(ll>base+.001){moved++;break;}
    swapNNI(e,b[alt],a[1]);for(int k=0;k<5;k++)length(edges[k],old[k]);
   }
  }
  verify();cerr<<"Five-branch NNI: "<<moved<<" moves / "<<tested<<" tests, logL "<<setprecision(12)<<logL()<<", "<<now()-start<<" s\n";return moved;
 }

 vector<vector<int>> ancestralTargets(int kbest=6){
  double start=now();int N=T.adj.size();constexpr int words=2,sites=128;vector<int>parent(N,-1),pe(N,-1),tin(N),tout(N),post;int clock=0;
  function<void(int,int)>dfs=[&](int u,int par){parent[u]=par;tin[u]=clock;if(u<T.n)clock++;for(int j=0;j<T.deg[u];j++){int e=T.adj[u][j],v=T.other(e,u);if(v==par)continue;pe[v]=e;dfs(v,u);}tout[u]=clock;post.push_back(u);};dfs(T.n,-1);
  vector<int>positions;for(int j=0;j<sites;j++){int p=(long long)j*P/sites;if(p<P&&Ptn.w[p]>0)positions.push_back(p);}
  int stride=(S+1)*words;vector<uint64_t>bits((size_t)N*stride,0);vector<array<double,4>>rateWeight(positions.size());
  int root=T.n;Message&r0=ensure(T.dir(T.adj[root][0],T.other(T.adj[root][0],root))),&r1=ensure(T.dir(T.adj[root][1],T.other(T.adj[root][1],root))),&r2=ensure(T.dir(T.adj[root][2],T.other(T.adj[root][2],root)));
  for(int j=0;j<(int)positions.size();j++){int p=positions[j];double lk[4],mx=-1e300,total=0;for(int k=0;k<K;k++){double v=0;for(int s=0;s<S;s++){size_t z=(size_t)(k*S+s)*P+p;v+=M.pi[s]*r0.v[z]*r1.v[z]*r2.v[z];}lk[k]=log(max(1e-290,v))+r0.sc[(size_t)k*P+p]+r1.sc[(size_t)k*P+p]+r2.sc[(size_t)k*P+p];mx=max(mx,lk[k]);}for(int k=0;k<K;k++){rateWeight[j][k]=exp(lk[k]-mx);total+=rateWeight[j][k];}for(int k=0;k<K;k++)rateWeight[j][k]/=total;}
  for(int u:post){if(u==root)continue;Message*A=nullptr,*B=nullptr;if(u>=T.n){int ch[2],z=0;for(int j=0;j<T.deg[u];j++)if(T.adj[u][j]!=pe[u])ch[z++]=T.adj[u][j];A=&ensure(T.dir(ch[0],T.other(ch[0],u)));B=&ensure(T.dir(ch[1],T.other(ch[1],u)));}
   for(int j=0;j<(int)positions.size();j++){int p=positions[j],state=255;if(u<T.n)state=Ptn.x[u][p];else{double q[20]={0};for(int k=0;k<K;k++){double norm=0;for(int s=0;s<S;s++){size_t z=(size_t)(k*S+s)*P+p;norm+=M.pi[s]*A->v[z]*B->v[z];}norm=max(norm,1e-290);for(int s=0;s<S;s++){size_t z=(size_t)(k*S+s)*P+p;q[s]+=rateWeight[j][k]*M.pi[s]*A->v[z]*B->v[z]/norm;}}int best=max_element(q,q+S)-q;if(q[best]>(S==4?.55:.35))state=best;}
    if(state<S){uint64_t bit=1ULL<<(j%64);bits[(size_t)u*stride+j/64]|=bit;bits[(size_t)u*stride+(state+1)*words+j/64]|=bit;}
   }
  }
  vector<vector<int>>ret(N);
  #pragma omp parallel for schedule(dynamic,8)
  for(int u=0;u<N;u++){if(u==root)continue;vector<pair<double,int>>best;const uint64_t*bu=bits.data()+(size_t)u*stride;
   for(int v=0;v<N;v++){if(pe[v]<0||!(tout[u]<=tin[v]||tout[v]<=tin[u]))continue;const uint64_t*bv=bits.data()+(size_t)v*stride;int overlap=0,same=0;for(int w=0;w<words;w++)overlap+=__builtin_popcountll(bu[w]&bv[w]);if(overlap<12)continue;for(int s=1;s<=S;s++)for(int w=0;w<words;w++)same+=__builtin_popcountll(bu[s*words+w]&bv[s*words+w]);double d=(overlap-same+1.)/(overlap+2.);
    if((int)best.size()<kbest){best.push_back({d,pe[v]});push_heap(best.begin(),best.end());}else if(d<best[0].first){pop_heap(best.begin(),best.end());best.back()={d,pe[v]};push_heap(best.begin(),best.end());}
   }sort(best.begin(),best.end());for(auto p:best)ret[u].push_back(p.second);
  }
  cerr<<"Ancestral-profile candidates: "<<now()-start<<" s\n";return ret;
 }
 void rewire(const vector<pair<int,Edge>>&changes){
  for(auto&kv:changes){invalidateDir(kv.first*2);invalidateDir(kv.first*2+1);if(peer){peer->invalidateDir(kv.first*2);peer->invalidateDir(kv.first*2+1);}}
  T.rewire(changes);for(auto&kv:changes){mat[kv.first]=M.matrix(T.ed[kv.first].t);if(peer)peer->mat[kv.first]=mat[kv.first];}
 }
// Preserve the edge cursor across time-limited passes so all taxa receive SPR search.
 int sprPass(int radius=3,double seconds=1e100,bool global=false,Likelihood*screen=nullptr,bool skipAdjacent=false){
  double start=now(),stop=min(deadline,start+seconds),sites=accumulate(Ptn.w.begin(),Ptn.w.end(),0.);int moves=0,trials=0,screened=0;peer=screen;if(screen)screen->peer=this;if(sprOrder.size()!=T.ed.size()){sprOrder=T.edgeOrder();sprCursor=0;}auto order=sprOrder;if(!order.empty())rotate(order.begin(),order.begin()+sprCursor%order.size(),order.end());vector<vector<int>>profiles;if(global&&P>0&&T.n>=3)profiles=ancestralTargets();
  for(int stem:order){if(now()>stop)break;sprCursor=(sprCursor+1)%order.size();
   for(int orient=0;orient<2;orient++){
    int u=orient?T.ed[stem].v:T.ed[stem].u,v=T.other(stem,u);if(u<T.n)continue;
    int ab[2],z=0;for(int j=0;j<T.deg[u];j++)if(T.adj[u][j]!=stem)ab[z++]=T.adj[u][j];int ae=ab[0],be=ab[1],a=T.other(ae,u),b=T.other(be,u);
    vector<pair<int,int>> targets;
    function<void(int,int,int)> visit=[&](int x,int par,int depth){if(depth>radius)return;for(int j=0;j<T.deg[x];j++){int f=T.adj[x][j],y=T.other(f,x);if(y==par)continue;targets.push_back({f,depth});visit(y,x,depth+1);}};
    visit(a,u,1);visit(b,u,1);
    if(global&&near){
     vector<uint8_t>inside(T.adj.size(),0);vector<pair<int,int>>stack={{v,u}};vector<int>leaves;
     while(!stack.empty()){auto up=stack.back();stack.pop_back();int x=up.first;inside[x]=1;if(x<T.n)leaves.push_back(x);else for(int k=0;k<T.deg[x];k++){int y=T.other(T.adj[x][k],x);if(y!=up.second)stack.push_back({y,x});}}
     vector<int>reps;if(!leaves.empty()){for(int j=0;j<min(4,(int)leaves.size());j++)reps.push_back(leaves[(long long)j*leaves.size()/min(4,(int)leaves.size())]);}
     unordered_set<int>done;for(auto p:targets)done.insert(p.first);done.insert(stem);done.insert(ae);done.insert(be);
     if(!profiles.empty())for(int f:profiles[v]){if(f==stem||f==ae||f==be||inside[T.ed[f].u]||inside[T.ed[f].v])continue;if(done.insert(f).second)targets.push_back({f,6});for(int x:{T.ed[f].u,T.ed[f].v})for(int j=0;j<T.deg[x];j++){int g=T.adj[x][j];if(g!=stem&&g!=ae&&g!=be&&!inside[T.ed[g].u]&&!inside[T.ed[g].v]&&done.insert(g).second)targets.push_back({g,7});}}
     vector<int>neighbors;unordered_set<int>used;
     for(int leaf:reps){int hit=0;for(int nb:(*near)[leaf])if(!inside[nb]&&used.insert(nb).second){neighbors.push_back(nb);if(++hit>=6)break;}}
     function<void(int,int,int)>around=[&](int x,int par,int depth){if(depth>2)return;for(int k=0;k<T.deg[x];k++){int f=T.adj[x][k],y=T.other(f,x);if(y==par||inside[y]||y==u)continue;if(done.insert(f).second)targets.push_back({f,10+depth});around(y,x,depth+1);}};
     for(int nb:neighbors)around(nb,-1,0);
    }
    // Radius-one proposals duplicate NNI; deeper proposals are the purpose of this pass.
    stable_sort(targets.begin(),targets.end(),[](auto x,auto y){return (x.second==1?100:x.second)<(y.second==1?100:y.second);});
    auto ec=edgeCoeff(stem);double base=eval(ec,T.ed[stem].t).ll;vector<double>screenBase;if(screen){auto sc=screen->edgeCoeff(stem);screenBase=screen->siteLL(sc,T.ed[stem].t);}
    bool accepted=false;
    for(auto tf:targets){if(now()>stop)break;int f=tf.first;if(skipAdjacent&&tf.second==1)continue;trials++;
     Edge oe=T.ed[stem],oa=T.ed[ae],ob=T.ed[be],of=T.ed[f];int x=of.u;
     Edge na=oa,nb=ob,nf=of;if(na.u==u)na.u=b;else na.v=b;na.t=clip(oa.t+ob.t,MINBL,MAXBL);
     if(nb.u==b)nb.u=x;else nb.v=x;nb.t=max(MINBL,of.t*.5);
     if(nf.u==x)nf.u=u;else nf.v=u;nf.t=max(MINBL,of.t*.5);
     vector<pair<int,Edge>> changes={{ae,na},{be,nb},{f,nf}};rewire(changes);
     if(screen){
      screen->optimizeEdge(stem,5);screen->optimizeEdge(be,4);screen->optimizeEdge(f,4);screen->optimizeEdge(stem,4);
      auto sc=screen->edgeCoeff(stem);auto sl=screen->siteLL(sc,T.ed[stem].t);double delta=0,sq=0,wt=0;
      for(int p=0;p<screen->P;p++){double d=sl[p]-screenBase[p],w=screen->Ptn.w[p];delta+=w*d;sq+=w*d*d;wt+=w;}
      bool reject=delta+2.8*sqrt(max(0.,sq-delta*delta/max(1.,wt))) < -1.;
      length(stem,oe.t);length(be,nb.t);length(f,nf.t);
      if(reject){rewire({{ae,oa},{be,ob},{f,of}});screened++;continue;}
     }
     double ll=optimizeEdge(stem,7);
     if((screen&&sites>2000)||ll>base-8.*sqrt(max(1.,sites/1000.))){
      optimizeEdge(be,6);ll=optimizeEdge(f,6);ll=optimizeEdge(stem,6);
      if(screen&&sites>2000){optimizeEdge(ae,5);ll=optimizeEdge(stem,5);}
      if(ll>base-1.5){optimizeEdge(ae,5);optimizeEdge(be,5);ll=optimizeEdge(f,5);}
     }
     if(ll>base+1e-3){moves++;accepted=true;break;}
     length(stem,oe.t);rewire({{ae,oa},{be,ob},{f,of}});
    }
    if(accepted)break;
   }
  }
  if(screen)screen->peer=nullptr;peer=nullptr;verify();cerr<<"SPR radius "<<radius<<(global?" + distant targets":"")<<": "<<moves<<" moves / "<<trials<<" trials ("<<screened<<" screened), logL "<<setprecision(12)<<logL()<<", "<<now()-start<<" s\n";return moves;
 }

 int perturb(mt19937&rng,int wanted){
  vector<int>eligible;for(int e=0;e<(int)T.ed.size();e++)if(T.ed[e].u>=T.n&&T.ed[e].v>=T.n)eligible.push_back(e);shuffle(eligible.begin(),eligible.end(),rng);int moved=0;
  for(int e:eligible){if(now()>deadline||moved>=wanted)break;auto original=edgeCoeff(e);double base=eval(original,T.ed[e].t).ll;pair<double,double>alts[2];for(int k=0;k<2;k++){auto c=quartetCoeff(e,k);alts[k]=optimize(c,max(.005,T.ed[e].t),5);}int alt=alts[1].second>alts[0].second?1:0;double d=alts[alt].second-base;
   double random=(rng()+.5)/(double(rng.max())+1.);if(d< -15.||random>exp(min(0.,d/4.)))continue;if((rng()%5)==0)alt=1-alt;
   int u=T.ed[e].u,v=T.ed[e].v,aa[2],bb[2],na=0,nb=0;for(int k=0;k<3;k++)if(T.adj[u][k]!=e)aa[na++]=T.adj[u][k];for(int k=0;k<3;k++)if(T.adj[v][k]!=e)bb[nb++]=T.adj[v][k];swapNNI(e,aa[1],bb[alt]);length(e,alts[alt].first);moved++;
  }
  cerr<<"Perturbation: "<<moved<<" weak-edge rearrangements\n";return moved;
 }
 void stochasticSearch(int rounds=6){
  Tree best=T;double bestLL=logL();mt19937 rng(713927);int misses=0;
  for(int r=0;r<rounds&&misses<3&&now()<deadline;r++){
   if(r){T=best;resetModel();}int moved=perturb(rng,max(3,T.n/(r%2?15:30)));if(!moved)break;branchPass();
   for(int j=0;j<18&&now()<deadline;j++){int n=nniPass(j%2);if(j%3==0)branchPass();if(!n)break;}branchPass(2);double score=logL();
   if(score>bestLL+.005){cerr<<"Stochastic improvement: "<<bestLL<<" -> "<<score<<"\n";best=T;bestLL=score;misses=0;}else misses++;
  }
  T=best;resetModel();
 }

 double modelCoordinate(int kind,int i=-1,int j=-1,int steps=9){
  double old=kind==0?M.alpha:(kind==1?M.ex[i*S+j]:M.pi[i]/(1-M.pi[i]));double center=log(old),lo=max(kind==0?log(.06):(kind==1?log(.025):log(.00001/.99999)),center-1.0),hi=min(kind==0?log(12.):(kind==1?log(50.):log(.999/.001)),center+1.0),originalMean=M.meanRate;vector<double>originalPi=M.pi,originalLengths;for(auto&e:T.ed)originalLengths.push_back(e.t);
  auto setvalue=[&](double x){if(kind==0)M.alpha=exp(x);else if(kind==1)M.ex[i*S+j]=M.ex[j*S+i]=exp(x);else{double value=exp(x)/(1+exp(x));M.pi=originalPi;for(int s=0;s<S;s++)M.pi[s]=s==i?value:originalPi[s]*(1-value)/(1-originalPi[i]);}M.update();if(kind)for(int e=0;e<(int)T.ed.size();e++)T.ed[e].t=clip(originalLengths[e]*M.meanRate/originalMean,MINBL,MAXBL);resetModel();};
  double bestLL=logL(),bestX=center;
  const double gr=.6180339887498949;double x1=hi-gr*(hi-lo),x2=lo+gr*(hi-lo);setvalue(x1);double f1=logL();setvalue(x2);double f2=logL();
  if(f1>bestLL){bestLL=f1;bestX=x1;}if(f2>bestLL){bestLL=f2;bestX=x2;}
  for(int k=0;k<steps&&now()<deadline;k++){if(f1<f2){lo=x1;x1=x2;f1=f2;x2=lo+gr*(hi-lo);setvalue(x2);f2=logL();if(f2>bestLL){bestLL=f2;bestX=x2;}}else{hi=x2;x2=x1;f2=f1;x1=hi-gr*(hi-lo);setvalue(x1);f1=logL();if(f1>bestLL){bestLL=f1;bestX=x1;}}}
  setvalue(bestX);return bestLL;
 }
 void fitModel(int rounds=2,bool optimizeBranches=true,bool frequencies=false){
  double start=now();
  for(int r=0;r<rounds&&now()<deadline;r++){
   double previous=logL();modelCoordinate(0,-1,-1,8);
   if(S==4){for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(now()<deadline)modelCoordinate(1,i,j,8);}
   if(S==4&&frequencies)for(int i=0;i<3&&now()<deadline;i++)modelCoordinate(2,i,-1,8);
   if(S==4){double scale=M.ex[2*S+3];for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)M.ex[i*S+j]=M.ex[j*S+i]=M.ex[i*S+j]/scale;M.update();resetModel();}
   if(optimizeBranches)branchPass();
   cerr<<"Model: alpha="<<M.alpha<<", rates";if(S==4)for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)cerr<<" "<<M.ex[i*S+j];double current=logL();if(S==4){cerr<<", frequencies";for(double f:M.pi)cerr<<" "<<f;}cerr<<", logL="<<current<<", "<<now()-start<<" s\n";if(r&&current-previous<max(.02,abs(current)*1e-8))break;
  }
 }

};
struct FullProposal {int e,u,v,b,c[2];double t[2];};
static pair<bool,double> fullScore(Alignment&a,Tree&T,Model&M,double deadline,int block=2048){
 double total=0.;for(int begin=0;begin<a.L;begin+=block){if(now()>deadline)return {false,0.};Patterns p(a,block,begin,true);Likelihood l(T,M,p);total+=l.logL();}return {true,total};
}
struct RateGuess{vector<uint8_t>rates;double confidence=0.,logL=0.;bool complete=false;};
static RateGuess assignRates(Alignment&a,Tree&T,Model&M,double deadline,Likelihood*reuse=nullptr){
 RateGuess ret;ret.rates.resize(a.L,0);double sum=0.,weight=0.,start=now();
 if(reuse){auto&p=reuse->Ptn;ret.logL=reuse->logL();auto posterior=reuse->categoryPosteriors();for(int j=0;j<(int)p.sourceColumns.size();j++){int q=p.columnPattern[j];if(q>=0)ret.rates[p.sourceColumns[j]]=max_element(posterior[q].begin(),posterior[q].end())-posterior[q].begin();}for(int q=0;q<p.P;q++)if(p.w[q]){sum+=p.w[q]*(*max_element(posterior[q].begin(),posterior[q].end()));weight+=p.w[q];}ret.complete=true;ret.confidence=sum/max(1.,weight);cerr<<"Gamma-category assignment: mean posterior "<<ret.confidence<<", "<<now()-start<<" s\n";return ret;}
 for(int begin=0;begin<a.L;begin+=2048){if(now()>deadline)return ret;Patterns p(a,2048,begin,true);Likelihood l(T,M,p);ret.logL+=l.logL();auto posterior=l.categoryPosteriors();
  for(int j=0;j<(int)p.sourceColumns.size();j++){int q=p.columnPattern[j];if(q>=0)ret.rates[p.sourceColumns[j]]=max_element(posterior[q].begin(),posterior[q].end())-posterior[q].begin();}
  for(int q=0;q<p.P;q++)if(p.w[q]){sum+=p.w[q]*(*max_element(posterior[q].begin(),posterior[q].end()));weight+=p.w[q];}
 }
 ret.complete=true;ret.confidence=sum/max(1.,weight);cerr<<"Gamma-category assignment: mean posterior "<<ret.confidence<<", "<<now()-start<<" s\n";return ret;
}

static void fullAlpha(Alignment&a,Tree&T,Model&M,double deadline){
 double start=now(),old=M.alpha,bestAlpha=old,best=-1e300,f[3]={-1e300,-1e300,-1e300};int evaluated=0;double x[3]={0.,-.12,.12};
 for(int k=0;k<3;k++){if(now()>deadline)break;M.alpha=clip(old*exp(x[k]),.06,12.);M.update();double bs=now();auto score=fullScore(a,T,M,deadline);if(!score.first)break;f[k]=score.second;evaluated++;if(score.second>best){best=score.second;bestAlpha=M.alpha;}if(k==0&&now()+4*(now()-bs)>deadline)break;}
 if(evaluated==3){double curv=f[1]-2*f[0]+f[2];if(curv<0){double dx=clip(.06*(f[1]-f[2])/curv,-.12,.12);if(abs(dx)>.0005){M.alpha=clip(old*exp(dx),.06,12.);M.update();auto score=fullScore(a,T,M,deadline);if(score.first&&score.second>best){best=score.second;bestAlpha=M.alpha;}}}}
 M.alpha=bestAlpha;M.update();cerr<<"Full-alignment alpha: "<<old<<" -> "<<M.alpha<<", "<<now()-start<<" s\n";
}

static bool fullRefine(Alignment&a,Tree&T,Model&M,Likelihood&training,double deadline,const string&out){
 double start=now();vector<FullProposal>proposals;
 for(int e:T.edgeOrder()){
  if(now()>deadline)return false;int u=T.ed[e].u,v=T.ed[e].v;if(u<T.n||v<T.n)continue;
  FullProposal q;q.e=e;q.u=u;q.v=v;int aa[2],bb[2],na=0,nb=0;for(int k=0;k<3;k++)if(T.adj[u][k]!=e)aa[na++]=T.adj[u][k];for(int k=0;k<3;k++)if(T.adj[v][k]!=e)bb[nb++]=T.adj[v][k];q.b=aa[1];q.c[0]=bb[0];q.c[1]=bb[1];
  for(int alt=0;alt<2;alt++){auto c=training.quartetCoeff(e,alt);q.t[alt]=training.optimize(c,max(.005,T.ed[e].t),7).first;}
  proposals.push_back(q);
 }
 for(auto&p:training.msg)p.reset();trimMemory(); // Release the search caches before allocating blocks of the entire alignment.
 int E=T.ed.size(),Q=proposals.size();vector<array<double,10>>delta(Q);vector<double>g(E,0.),h(E,0.);double baseline=0.;int block=2048;
 auto variants=[](double t){return array<double,5>{t,clip(t*.5,MINBL,MAXBL),clip(t*2,MINBL,MAXBL),.001,.03};};
 auto order=T.edgeOrder();int blocks=(a.L+block-1)/block;
 for(int begin=0;begin<a.L;begin+=block){
  if(now()>deadline)return false;double bs=now();Patterns p(a,block,begin,true);Likelihood l(T,M,p);vector<double>old(E);
  for(int e:order){auto c=l.edgeCoeff(e);auto ev=l.eval(c,T.ed[e].t);old[e]=ev.ll;g[e]+=ev.d1;h[e]+=ev.d2;}
  baseline+=old[0];
  for(int j=0;j<Q;j++){auto&q=proposals[j];for(int alt=0;alt<2;alt++){auto c=l.quartetCoeff(q.e,alt);auto ts=variants(q.t[alt]);for(int k=0;k<5;k++)delta[j][alt*5+k]+=l.eval(c,ts[k]).ll-old[q.e];}}
  cerr<<"Full-alignment block "<<begin/block+1<<"/"<<blocks<<": "<<now()-bs<<" s\n";
  if(begin==0&&blocks>1){double predicted=(now()-bs)*(blocks-1);if(now()+predicted*1.2>deadline){cerr<<"Full-alignment NNI pass would exceed remaining time; keeping completed search.\n";return false;}}
 }
 struct Pick{int j,alt,k;double d;};vector<Pick>picks;
 for(int j=0;j<Q;j++){int k=max_element(delta[j].begin(),delta[j].end())-delta[j].begin();if(delta[j][k]>.01)picks.push_back({j,k/5,k%5,delta[j][k]});}
 sort(picks.begin(),picks.end(),[](auto left,auto right){return left.d>right.d;});vector<uint8_t>blocked(T.adj.size());vector<Pick>independent;
 for(auto p:picks){auto&q=proposals[p.j];if(blocked[q.u]||blocked[q.v])continue;independent.push_back(p);blocked[q.u]=blocked[q.v]=1;for(int x:{q.u,q.v})for(int k=0;k<T.deg[x];k++)blocked[T.other(T.adj[x][k],x)]=1;}
 Tree original=T;double current=baseline;int accepted=0;
 for(int take=independent.size();take>0&&now()<deadline;take/=2){
  T=original;for(int j=0;j<take;j++){auto p=independent[j];auto&q=proposals[p.j];T.swapSub(q.b,q.c[p.alt],q.u,q.v);T.ed[q.e].t=variants(q.t[p.alt])[p.k];}
  auto sc=fullScore(a,T,M,deadline,block);if(!sc.first){T=original;return false;}if(sc.second>baseline+1e-4){current=sc.second;accepted=take;T.write(out,a.names);break;}
  T=original;
 }
 // A damped Newton step optimizes all branch lengths against the complete mixture likelihood.
 Tree top=T;vector<double>change(E);for(int e=0;e<E;e++){
  int u=original.ed[e].u,v=original.ed[e].v;if(accepted&&(blocked[u]||blocked[v]))continue;
  double t=original.ed[e].t,d=h[e]<-1e-8?-g[e]/h[e]:(g[e]>0?max(.01,t*.2):-t*.3);change[e]=clip(d,-t*.8,max(.02,t));
 }
 bool branchAccepted=false;
 for(double step=.5;step>=.0625&&now()<deadline;step*=.5){T=top;for(int e=0;e<E;e++)T.ed[e].t=clip(T.ed[e].t+step*change[e],MINBL,MAXBL);auto sc=fullScore(a,T,M,deadline,block);if(!sc.first){T=top;break;}if(sc.second>current+1e-4){current=sc.second;branchAccepted=true;T.write(out,a.names);break;}T=top;}
 cerr<<"Full-alignment refinement: "<<accepted<<" NNI moves, branches "<<branchAccepted<<", logL "<<setprecision(14)<<baseline<<" -> "<<current<<", "<<now()-start<<" s\n";return accepted||branchAccepted;
}

static bool assignedWorkflow(Alignment&a,Tree&T,Model&M,vector<vector<int>>&knn,int cap,double start,double budget,const string&out){
 if(a.n<200||16.*a.n*(a.S+2)*a.L>28e9)return false;
 Tree original=T;Model originalModel=M;double deadline=start+budget*.73;
 {Patterns coarse(a,min(a.L,a.S==4?700:500));Likelihood l(T,M,coarse);l.deadline=deadline;l.branchPass(2);l.fitModel(2);for(int j=0;j<2&&now()<deadline;j++){l.nniPass(j%2);l.branchPass();}if(now()<deadline){l.modelCoordinate(0,-1,-1,9);l.branchPass();}}
 auto guess=assignRates(a,T,M,deadline);array<int,4>occupancy{};if(guess.complete)for(int c:guess.rates)occupancy[c]++;bool occupied=*min_element(occupancy.begin(),occupancy.end())>=max(1,int(a.L*.02));if(!guess.complete||guess.confidence<.995||!occupied){T=original;M=originalModel;return false;}
 Tree baselineTree=T;Model baselineModel=M;double baseline=guess.logL;vector<uint8_t>classes=move(guess.rates);
 Patterns patterns(a,a.L,-1,false,&classes);Likelihood l(T,M,patterns);l.near=&knn;l.deadline=deadline;
 auto refresh=[&](){if(now()>deadline)return;auto next=assignRates(a,T,M,deadline);if(!next.complete)return;int changed=0;for(int p=0;p<a.L;p++)changed+=classes[p]!=next.rates[p];cerr<<"Rate-category refresh: "<<changed<<" changes\n";if(changed){classes=move(next.rates);for(auto&p:l.msg)p.reset();trimMemory();patterns=Patterns(a,a.L,-1,false,&classes);l.P=patterns.P;l.resetModel();}};
 auto improveNNI=[&](int rounds,bool updateRates){int total=0;for(int j=0;j<rounds&&now()<deadline;j++){int nm=l.nniPass(j%2);total+=nm;if(j%3==0)l.branchPass();T.write(out,a.names);if(!nm)break;if(updateRates&&j%5==4)refresh();}return total;};
 const bool longAlignment=a.L>4000;
 l.branchPass(2);improveNNI(longAlignment?6:25,true);l.thoroughNNI();improveNNI(longAlignment?3:12,true);
 for(int cycle=0;cycle<(longAlignment?1:2)&&now()<deadline;cycle++){l.fitModel(cycle?2:3,true,true);refresh();int moved=improveNNI(longAlignment?6:15,true);moved+=l.thoroughNNI();if(!moved&&cycle)break;}
 // Interleave local branch fitting while substantial NNI improvement remains on long data.
 if(longAlignment)for(int localRound=0;localRound<3&&now()-start<(deadline-start)*.45;localRound++){int moved=improveNNI(6,true);moved+=l.thoroughNNI();if(!moved)break;if(localRound==1){l.fitModel(1,true,false);refresh();}}
 if(a.L<=8000&&now()-start<(deadline-start)*.4){
  Tree first=T;double firstLL=l.logL();vector<float>variance;auto d=distances(a,M,a.S==4?4000:8000,true,&variance);knn=nearestLists(d,a.n);T=neighborJoin(move(d),a.n,move(variance));l.resetModel();l.branchPass(2);improveNNI(25,false);l.branchPass();double secondLL=l.logL();cerr<<"Assigned starting trees: "<<firstLL<<" versus "<<secondLL<<"\n";if(secondLL<firstLL){T=first;l.resetModel();}T.write(out,a.names);
 }
 unique_ptr<Patterns>screenPatterns;unique_ptr<Likelihood>screen;
 auto newScreen=[&](int phase){screen.reset();screenPatterns.reset();if(patterns.P>700){screenPatterns=make_unique<Patterns>(a,min(192,a.L),-1-phase,false,&classes,32);screen=make_unique<Likelihood>(T,M,*screenPatterns);}};
 for(int phase=0;phase<5&&now()<deadline;phase++){newScreen(phase);int moved=l.sprPass(phase?5:3,max(1.,(deadline-now())*.3),phase>=1,screen.get(),true);T.write(out,a.names);int adjacent=improveNNI(longAlignment?6:15,false);int thorough=l.thoroughNNI();if(thorough)adjacent+=improveNNI(longAlignment?4:10,false);l.branchPass();if(!moved&&!thorough&&!adjacent&&phase>=2)break;}
 if(now()-start<(deadline-start)*.8){l.fitModel(6,true,true);refresh();improveNNI(longAlignment?6:15,true);l.thoroughNNI();improveNNI(longAlignment?4:10,false);l.branchPass();newScreen(7);l.sprPass(4,max(1.,(deadline-now())*.3),true,screen.get(),true);}
 improveNNI(longAlignment?6:12,false);for(int round=0;round<3&&now()<deadline;round++){int nm=l.thoroughNNI(true);if(!nm)break;improveNNI(longAlignment?4:10,false);}l.branchPass(2);if(now()<deadline)l.stochasticSearch(longAlignment?2:(a.n>3000?4:6));l.branchPass();T.write(out,a.names);
 // Reserve time for model/branch cleanup even when the topology search used its allocation.
 l.deadline=start+budget*.83;if(now()<l.deadline)l.fitModel(a.S==4?2:1,true,true);
 auto actual=fullScore(a,T,M,start+budget);if(!actual.first||actual.second<baseline-.01){cerr<<"Assigned workflow did not improve the initial full-mixture likelihood; restoring its starting tree.\n";T=baselineTree;M=baselineModel;l.resetModel();T.write(out,a.names);}else cerr<<"Assigned workflow, full-mixture logL: "<<baseline<<" -> "<<actual.second<<"\n";
 for(int round=0;round<(a.L>3*cap?5:3)&&now()<start+budget;round++){l.resetModel();bool improved=fullRefine(a,T,M,l,start+budget,out);if(!round&&now()<start+budget)fullAlpha(a,T,M,start+budget);if(!improved)break;}
 T.write(out,a.names);return true;
}

int main(int argc,char**argv){
 try{
  if(argc<3){cerr<<"Usage: run.sh alignment.fasta output.nwk threads\n";return 2;}int threads=argc>3?max(1,atoi(argv[3])):8;omp_set_num_threads(threads);omp_set_dynamic(0);double start=now();
  Alignment a(argv[1]);if(!a.variable){auto flat=constantTree(a.n);flat.write(argv[2],a.names);cerr<<"No conflicting observed states; zero branches maximize the likelihood.\n";return 0;}Model m(a);vector<float>variance;auto D=distances(a,m,a.S==4?4000:8000,false,&variance);auto knn=nearestLists(D,a.n);Tree T=neighborJoin(move(D),a.n,move(variance));T.write(argv[2],a.names);
  int cap=12000;double memlimit=24e9;cap=min(cap,max(256,(int)(memlimit/(a.n*64.*(a.S+2)))));if(const char*c=getenv("TREEBUILD_SITES"))cap=atoi(c);
  double budget=a.n>=5000?36000:6200;if(const char*c=getenv("TREEBUILD_SECONDS"))budget=atof(c);
  if(assignedWorkflow(a,T,m,knn,cap,start,budget,argv[2])){cerr<<"Done: "<<now()-start<<" s, alpha="<<m.alpha<<"\n";return 0;}
  double searchBudget=cap<a.L?budget*.55:budget;
  bool sampledModel=cap>2000&&a.L>2000;
  if(sampledModel){Patterns modelPat(a,min(cap,a.S==4?1500:1000));Likelihood train(T,m,modelPat);train.deadline=start+searchBudget;train.branchPass(2);train.fitModel(2);for(int k=0;k<3;k++)if(!train.nniPass(k%2))break;T.write(argv[2],a.names);}
  Patterns pat(a,cap);Likelihood L(T,m,pat);cerr<<"Initial logL "<<setprecision(12)<<L.logL()<<"\n";
  L.near=&knn;L.deadline=start+searchBudget;L.branchPass(2);if(!sampledModel)L.fitModel(2);T.write(argv[2],a.names);
  for(int r=0;r<20&&now()-start<searchBudget;r++){int moves=L.nniPass(r%2);if(r%3==0)L.branchPass();T.write(argv[2],a.names);if(!moves){if(r>0)break;}}
  if(now()<L.deadline){
   if(!sampledModel)L.fitModel(2);else{Patterns mp(a,min(cap,a.S==4?1500:1000));Likelihood train(T,m,mp);train.deadline=L.deadline;train.fitModel(1,false);L.resetModel();L.branchPass();}
   for(int j=0;j<12&&now()<L.deadline;j++){int nm=L.nniPass(j%2);if(j%3==0)L.branchPass();if(!nm)break;}T.write(argv[2],a.names);
  }
  if(now()-start<searchBudget*.35){
   Tree first=T;double firstLL=L.logL();vector<float>v2;auto d2=distances(a,m,a.S==4?4000:8000,true,&v2);knn=nearestLists(d2,a.n);T=neighborJoin(move(d2),a.n,move(v2));L.resetModel();L.branchPass(2);
   for(int j=0;j<25&&now()-start<searchBudget;j++){int nm=L.nniPass(j%2);if(j%3==0)L.branchPass();if(!nm)break;}
   L.branchPass();double secondLL=L.logL();cerr<<"Starting-tree comparison: "<<firstLL<<" versus "<<secondLL<<"\n";if(secondLL<firstLL){T=first;L.resetModel();}T.write(argv[2],a.names);
  }
  unique_ptr<Patterns>assignedPat;unique_ptr<Likelihood>assigned;vector<uint8_t>rateAssignments;Tree beforeAssigned=T;Model beforeAssignedModel=m;double beforeAssignedLL=0.;
  if(a.n>=200&&16.*a.n*(a.S+2)*a.L<28e9&&now()-start<searchBudget*.75){
   auto guess=assignRates(a,T,m,start+searchBudget,cap>=a.L?&L:nullptr);
   if(guess.complete&&guess.confidence>.995){searchBudget=min(searchBudget,budget*.65);beforeAssignedLL=guess.logL;for(auto&p:L.msg)p.reset();trimMemory();rateAssignments=move(guess.rates);assignedPat=make_unique<Patterns>(a,a.L,-1,false,&rateAssignments);assigned=make_unique<Likelihood>(T,m,*assignedPat);assigned->near=&knn;assigned->deadline=start+searchBudget;}
  }
  Likelihood&search=assigned?*assigned:L;
  if(assigned){search.branchPass();for(int j=0;j<20&&now()<search.deadline;j++){int nm=search.nniPass(j%2);if(j%3==0)search.branchPass();if(!nm)break;}T.write(argv[2],a.names);}
  unique_ptr<Patterns>screenPat;unique_ptr<Likelihood>screen;
  if(pat.P>700){screenPat=make_unique<Patterns>(a,min(192,cap),-1,false,assigned?&rateAssignments:nullptr,assigned?32:128);screen=make_unique<Likelihood>(T,m,*screenPat);}
  for(int r=0;r<5&&now()-start<searchBudget;r++){
   if(screen){screen.reset();screenPat=make_unique<Patterns>(a,min(192,cap),-1-r,false,assigned?&rateAssignments:nullptr,assigned?32:128);screen=make_unique<Likelihood>(T,m,*screenPat);}int moved=search.sprPass(r==0?3:5,max(5.,(searchBudget-(now()-start))*.3),r>=2,screen.get());T.write(argv[2],a.names);
   for(int j=0;j<15&&now()-start<searchBudget;j++){int nm=search.nniPass(j%2);T.write(argv[2],a.names);if(!nm)break;}
   search.branchPass();if(!moved&&r>=2)break;
  }
  if(now()-start<searchBudget*.75){
   if(!sampledModel||assigned){search.fitModel(assigned?6:3,true,true);}else{Patterns mp(a,min(cap,a.S==4?1500:1000));Likelihood train(T,m,mp);train.deadline=start+searchBudget;train.fitModel(1,false);search.resetModel();}
   for(int j=0;j<15&&now()-start<searchBudget;j++){int nm=search.nniPass(j%2);if(!nm)break;}
   search.branchPass();if(screen)screen->resetModel();search.sprPass(4,max(1.,(searchBudget-(now()-start))*.3),true,screen.get());
  }
  if(now()<search.deadline)search.thoroughNNI(true);
  if(now()<search.deadline){for(int j=0;j<10&&now()<search.deadline;j++){int nm=search.nniPass(j%2);if(!nm)break;}search.branchPass(2);search.stochasticSearch(a.n>3000?4:6);}
  search.branchPass();T.write(argv[2],a.names);
  if(assigned){auto actual=fullScore(a,T,m,start+budget);if(actual.first){cerr<<"Assigned-rate search, full-mixture logL: "<<beforeAssignedLL<<" -> "<<actual.second<<"\n";if(actual.second<beforeAssignedLL-.01){T=beforeAssigned;m=beforeAssignedModel;search.resetModel();T.write(argv[2],a.names);}}}
  if(cap<a.L||assigned)for(int r=0;r<(a.L>3*cap?5:3)&&now()<start+budget;r++){search.resetModel();bool improved=fullRefine(a,T,m,search,start+budget,argv[2]);if(r==0&&now()<start+budget)fullAlpha(a,T,m,start+budget);if(!improved)break;}T.write(argv[2],a.names);cerr<<"Done: "<<now()-start<<" s, alpha="<<m.alpha<<"\n";
 }catch(exception&e){cerr<<"treebuild: "<<e.what()<<"\n";return 1;}return 0;
}
