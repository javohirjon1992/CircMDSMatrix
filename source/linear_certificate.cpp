// Evaluate the new two-pass bound and monomial-first W certificate.
// The original joint sorted search is an independent comparison.
#define PAIR_AUDIT_LIBRARY
#include "pair_audit.cpp"
Cert linear_certificate(const GF&g) {
 auto L=linear_pair(g);
 Cert s{g.c[L.a],L.cost,1000000,0,0,0,false,false};
 U xi=g.iv(2),xii=g.iv(4);
 s.mono1=criterion(g,4,xi);s.mono2=criterion(g,2,xii);
 s.mu=min(g.c[4]+g.c[xi],g.c[2]+g.c[xii]);
 auto accept=[&](U a,U b){int t=g.c[a]+g.c[b];if(t<s.W&&criterion(g,a,b)){s.W=t;s.a=a;s.b=b;}};
 accept(4,xi);accept(2,xii);
 if(s.W!=s.c2) {
  vector<U> a(g.N-2);iota(a.begin(),a.end(),2);
  sort(a.begin(),a.end(),[&](U x,U y){return make_pair(g.c[x],x)<make_pair(g.c[y],y);});
  for(size_t i=0;i<a.size();++i){
   if(g.c[a[i]]+s.cs>=s.W)break;
   for(size_t j=i+1;j<a.size();++j){
    if(g.c[a[i]]+g.c[a[j]]>=s.W)break;
    accept(a[i],a[j]);
   }
  }
 }
 if(!s.a||!mds(g,{1,1,s.a,s.b}))throw runtime_error("no witness or invalid witness");
 return s;
}
int main(int argc,char **argv) {
 if(argc!=2)return 2;
 ofstream o(string(argv[1])+"/linear_certificates.csv");
 o<<"n,f_hex,c_star,c2,W,a,b,X_direct,margin,monomial1_MDS,monomial2_MDS\n";
 for(int n=4;n<=16;++n) {
  for(U f:polys(n)) {
   GF g(f,n);Cert s=linear_certificate(g);
   if(s.W>=s.c2+s.cs)throw runtime_error("certificate failed");
   o<<n<<','<<hx(f)<<','<<s.cs<<','<<s.c2<<','<<s.W<<','<<hx(s.a)<<','<<hx(s.b)<<','<<4*s.W+12*n<<','<<s.c2+s.cs-s.W<<','<<s.mono1<<','<<s.mono2<<'\n';
  }
  cerr<<"degree "<<n<<" completed\n";o.flush();
 }
}
