#define main previous_core_main
#include "src/core.cpp"
#undef main
#include <limits>
using Clock=std::chrono::steady_clock;
struct PairResult{int cost;U a,b;};
PairResult linear_pair(const GF&g){
 U a=2;for(U x=3;x<g.N;x++)if(g.c[x]<g.c[a])a=x;
 U z=g.iv(a), b=0;for(U x=2;x<g.N;x++)if(x!=a&&x!=z&&(!b||g.c[x]<g.c[b]))b=x;
 if(!b)throw runtime_error("no admissible pair");return {g.c[a]+g.c[b],a,b};
}
PairResult sorted_pair(const GF&g){
 vector<U> a(g.N-2);iota(a.begin(),a.end(),2);
 sort(a.begin(),a.end(),[&](U x,U y){return make_pair(g.c[x],x)<make_pair(g.c[y],y);});
 PairResult best{numeric_limits<int>::max(),0,0};
 for(size_t i=0;i<a.size();i++){
  if(g.c[a[i]]+g.c[a.front()]>=best.cost)break;
  for(size_t j=i+1;j<a.size();j++){
   int v=g.c[a[i]]+g.c[a[j]];if(v>=best.cost)break;
   if(g.m(a[i],a[j])!=1){best={v,a[i],a[j]};break;}
  }
 }
 return best;
}
#ifndef PAIR_AUDIT_LIBRARY
int main(int argc,char**argv){
 if(argc!=2)return 2;
 ofstream o(string(argv[1])+"/pair_benchmark.csv");o<<"n,f_hex,c_linear,c_sorted,c_old,W,witness_a,witness_b,linear_a,linear_b,linear_ns,sorted_ns,old_certificate_ns,linear_payload_bytes,sorted_payload_bytes\n";
 for(int n=4;n<=16;n++){
  for(U f:polys(n)){
   GF g(f,n);PairResult x{},y{};using namespace chrono;
   // Alternate timings over 3 repetitions; retain median for each basis.
   array<long long,3> t1{},t2{};
   for(int i=0;i<3;i++){auto a=Clock::now();if(i%2==0){x=linear_pair(g);auto b=Clock::now();y=sorted_pair(g);auto c=Clock::now();t1[i]=duration_cast<nanoseconds>(b-a).count();t2[i]=duration_cast<nanoseconds>(c-b).count();}
    else{y=sorted_pair(g);auto b=Clock::now();x=linear_pair(g);auto c=Clock::now();t2[i]=duration_cast<nanoseconds>(b-a).count();t1[i]=duration_cast<nanoseconds>(c-b).count();}}
   sort(t1.begin(),t1.end());sort(t2.begin(),t2.end());auto t=Clock::now();auto s=certify(g);auto elapsed=duration_cast<nanoseconds>(Clock::now()-t).count();
   if(x.cost!=y.cost||x.cost!=s.c2||s.W>=s.c2+s.cs||!criterion(g,x.a,x.b)&&x.cost>s.W)throw runtime_error("mismatch");
   // Scalar-state estimate: 3 field indices, 2 cost values, 1 result (not RSS).
   o<<n<<','<<hx(f)<<','<<x.cost<<','<<y.cost<<','<<s.c2<<','<<s.W<<','<<hx(s.a)<<','<<hx(s.b)<<','<<hx(x.a)<<','<<hx(x.b)<<','<<t1[1]<<','<<t2[1]<<','<<elapsed<<','<<sizeof(PairResult)+3*sizeof(U)<<','<<(g.N-2)*sizeof(U)<<'\n';
  }
  o.flush();cerr<<"degree "<<n<<" complete\n";
 }
}
#endif
