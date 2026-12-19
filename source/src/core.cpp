// Self-contained exact GF(2^n) laboratory; C++17, no external dependencies.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using U=uint32_t; using Row=array<U,4>; using Mat=array<Row,4>;
int wt(U x){return __builtin_popcount(x);}
int deg(U x){return x?31-__builtin_clz(x):-1;}
U mul(U a,U b,U f,int n){U r=0,hi=1u<<n;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&hi)a^=f;}return r;}
U power(U a,U e,U f,int n){U r=1;while(e){if(e&1)r=mul(r,a,f,n);a=mul(a,a,f,n);e>>=1;}return r;}
U pgcd(U a,U b){while(b){while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));swap(a,b);}return a;}
bool irreducible(U f,int n){if(deg(f)!=n||!(f&1))return false;U a=2;for(int k=1;k<=n;k++){a=mul(a,a,f,n);if(k<=n/2&&pgcd(a^2,f)!=1)return false;}return a==2;}
string hx(U x){ostringstream os;os<<"0x"<<hex<<uppercase<<x;return os.str();}
struct GF{
 U f,N;int n;vector<U> inv,table;vector<int> c;
 GF(U F,int Nbits):f(F),N(1u<<Nbits),n(Nbits),c(N){
  vector<int> pop(N);for(U i=1;i<N;i++)pop[i]=pop[i>>1]+(i&1);
  for(U a=1;a<N;a++){U b=a;int s=0;for(int j=0;j<n;j++){s+=pop[b];b<<=1;if(b&N)b^=f;}c[a]=s-n;}
  if(n<=8){table.resize(N*N);inv.resize(N);for(U a=0;a<N;a++)for(U b=0;b<N;b++){U r=mul(a,b,f,n);table[a*N+b]=r;if(r==1)inv[a]=b;}}
 }
 U m(U a,U b)const{return table.empty()?mul(a,b,f,n):table[a*N+b];}
 U iv(U a)const{if(!a)throw runtime_error("zero inverse");return inv.empty()?power(a,N-2,f,n):inv[a];}
};
Mat circ(Row r){Mat A;for(int i=0;i<4;i++)for(int j=0;j<4;j++)A[i][j]=r[(j-i+4)%4];return A;}
bool criterion(const GF&g,U a,U b){
 if(a<2||b<2||a==b||g.m(a,b)==1)return false;
 U a2=g.m(a,a),b2=g.m(b,b);
 if(a==b2||b==a2)return false;
 return (a2^g.m(a,b2)^a^1)&&(a2^g.m(b2,b)^b^1)&&(g.m(a2,b)^b2^b^1)&&(g.m(a2,a)^a^b2^1);
}
vector<vector<int>> comb(int k){vector<vector<int>> out;for(int mask=1;mask<16;mask++)if(wt(mask)==k){vector<int> t;for(int i=0;i<4;i++)if(mask>>i&1)t.push_back(i);out.push_back(t);}return out;}
const auto c2s=comb(2),c3s=comb(3);
U det3(const GF&g,const Mat&A,const vector<int>&r,const vector<int>&c){
 U a=A[r[0]][c[0]],b=A[r[0]][c[1]],d=A[r[0]][c[2]],e=A[r[1]][c[0]],f=A[r[1]][c[1]],h=A[r[1]][c[2]],i=A[r[2]][c[0]],j=A[r[2]][c[1]],k=A[r[2]][c[2]];
 return g.m(a,g.m(f,k)^g.m(h,j))^g.m(b,g.m(e,k)^g.m(h,i))^g.m(d,g.m(e,j)^g.m(f,i));
}
bool mds(const GF&g,Row r){
 Mat A=circ(r);for(auto a:r)if(!a)return false;
 if(!(r[0]^r[1]^r[2]^r[3]))return false; // determinant = sum^4
 for(auto&i:c2s)for(auto&j:c2s)if(g.m(A[i[0]][j[0]],A[i[1]][j[1]])==g.m(A[i[0]][j[1]],A[i[1]][j[0]]))return false;
 for(auto&i:c3s)for(auto&j:c3s)if(!det3(g,A,i,j))return false;
 return true;
}
struct Cert{int cs,c2,W,mu;U a,b;bool mono1,mono2;};
Cert certify(const GF&g){
 vector<U> a(g.N-2);iota(a.begin(),a.end(),2);
 sort(a.begin(),a.end(),[&](U x,U y){return make_pair(g.c[x],x)<make_pair(g.c[y],y);});
 Cert s{g.c[a.front()],1000000,1000000,0,0,0,false,false};
 // Strict branch-and-bound. No arbitrary candidate truncation; evaluate all pairs able to improve either bound.
 for(size_t i=0;i<a.size();i++){
  U x=a[i];if(g.c[x]+s.cs>max(s.c2,s.W))break;
  for(size_t j=i+1;j<a.size();j++){
   U y=a[j];int t=g.c[x]+g.c[y];if(t>max(s.c2,s.W))break;
   if(g.m(x,y)==1)continue;
   s.c2=min(s.c2,t);
   if(criterion(g,x,y)&&(t<s.W||(t==s.W&&make_pair(min(x,y),max(x,y))<make_pair(s.a,s.b)))){s.W=t;s.a=min(x,y);s.b=max(x,y);}
  }
 }
 if(!s.a||!mds(g,{1,1,s.a,s.b}))throw runtime_error("witness / verification failed");
 U xi=g.iv(2),xii=g.iv(4);
 s.mono1=criterion(g,4,xi);s.mono2=criterion(g,2,xii);
 s.mu=min(g.c[4]+g.c[xi],g.c[2]+g.c[xii]);return s;
}
vector<U> polys(int n){vector<U> v;for(U f=(1u<<n)|1;f<(1u<<(n+1));f+=2)if(irreducible(f,n))v.push_back(f);return v;}
int cost(const GF&g,const Row&r){int v=0;for(U a:r)v+=g.c[a];return v;}
bool canonical(Row r){auto q=r;for(int k=0;k<3;k++){rotate(q.begin(),q.begin()+1,q.end());if(q<r)return false;}return true;}
struct Stats{uint64_t checked=0,mds_count=0,viol=0,tight[3]={},mincount=0;int mincost=1000000;};
void test(const GF&g,const Cert&s,const Row&r,Stats&st,bool emit,ofstream&out){
 st.checked++;if(!mds(g,r))return;st.mds_count++;
 int k=count(r.begin(),r.end(),1),v=cost(g,r);
 if(k>2||v<s.c2+(2-k)*s.cs)st.viol++;
 if(k<=2&&v==s.c2+(2-k)*s.cs)st.tight[k]++;
 if(v<st.mincost){st.mincost=v;st.mincount=1;}else if(v==st.mincost)st.mincount++;
 if(emit){out<<hx(g.f);for(auto x:r)out<<','<<hx(x);out<<','<<v<<','<<4*v+12*g.n<<','<<k<<'\n';}
}
int main(int argc,char**argv){
 try{
 if(argc<3)throw runtime_error("core survey|validation OUT [lo hi cutoff]");
 string mode=argv[1],out=argv[2];
 if(mode=="survey"){
  int lo=argc>3?stoi(argv[3]):4,hi=argc>4?stoi(argv[4]):16;if(lo<4||hi>16||lo>hi)throw runtime_error("degree range 4..16");
  ofstream o(out+"/per_basis_minima.csv");o<<"n,f_hex,weight,c_star,c2,Sigma_min,Xd_min,witness_a,witness_b,c2_plus_cstar,certified_by_Thm2,mu_f,mono1_MDS,mono2_MDS\n";
  uint64_t total=0;
  for(int n=lo;n<=hi;n++){auto ps=polys(n);for(U f:ps){GF g(f,n);auto s=certify(g);bool ok=s.W<s.c2+s.cs;
    o<<n<<','<<hx(f)<<','<<wt(f)<<','<<s.cs<<','<<s.c2<<','<<s.W<<','<<4*s.W+12*n<<','<<hx(s.a)<<','<<hx(s.b)<<','<<s.c2+s.cs<<','<<(ok?"True":"False")<<','<<s.mu<<','<<(s.mono1?"True":"False")<<','<<(s.mono2?"True":"False")<<'\n';total++;
  }o.flush();cout<<"degree "<<n<<": "<<ps.size()<<" irreducible polynomials; total "<<total<<endl;}
 }
 else if(mode=="validation"){
  int cutoff=argc>3?stoi(argv[3]):16;bool full=argc>4?stoi(argv[4])!=0:true;
  if(cutoff<0||cutoff>20)throw runtime_error("census cutoff must be 0..20");
  ofstream rows(out+"/census8.csv"),sum(out+"/validation.csv"),criteria(out+"/criterion8.csv");
  rows<<"f_hex,u0,u1,u2,u3,Sigma,Xd,k\n";
  sum<<"n,f_hex,checked,mds,violations,tight_k0,tight_k1,tight_k2,Sigma_min,minimizers\n";
  criteria<<"f_hex,pairs_checked,mds_pairs,disagreements\n";
  for(int n:{4,5,8}){
   if(n!=8&&!full)continue;
   for(U f:polys(n)){GF g(f,n);auto s=certify(g);Stats st;Row r{};
    vector<U> allowed;for(U a=1;a<g.N;a++)if(n!=8||g.c[a]<=cutoff)allowed.push_back(a);
    function<void(int,int)> rec=[&](int j,int c){if(j==4){if(n!=8||canonical(r))test(g,s,r,st,n==8,rows);return;}
     for(U a:allowed){if(n==8&&c+g.c[a]>cutoff)continue;r[j]=a;rec(j+1,c+g.c[a]);}};
    rec(0,0);
    sum<<n<<','<<hx(f)<<','<<st.checked<<','<<st.mds_count<<','<<st.viol<<','<<st.tight[0]<<','<<st.tight[1]<<','<<st.tight[2]<<','<<st.mincost<<','<<st.mincount<<'\n';
    if(n==8){uint64_t ct=0,dis=0;for(U a=0;a<g.N;a++)for(U b=0;b<g.N;b++){bool t=mds(g,{1,1,a,b}),z=criterion(g,a,b);ct+=t;dis+=(t!=z);}criteria<<hx(f)<<','<<uint64_t(g.N)*g.N<<','<<ct<<','<<dis<<'\n';if(dis)throw runtime_error("criterion disagreement");}
    if(st.viol||(st.mds_count&&st.mincost<s.W))throw runtime_error("bound failed");
   }
   cout<<"validated degree "<<n<<endl;
  }
 }
 else throw runtime_error("unknown mode");
 }catch(const exception&e){cerr<<"ERROR: "<<e.what()<<endl;return 1;}
}
