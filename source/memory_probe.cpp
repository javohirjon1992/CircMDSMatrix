#define main previous_core_main
#include "src/core.cpp"
#undef main
#include <limits>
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

int main(int argc,char**argv){
 if(argc!=2)return 2;
 GF g(0x1002d,16);
 if(!irreducible(g.f,g.n)){g=GF(polys(16).front(),16);}
 cout<<"polynomial "<<hx(g.f)<<"\n";
 if(string(argv[1])=="linear"){auto v=linear_pair(g);cout<<"c2 "<<v.cost<<"\n";}
 else {{vector<U> v(g.N-2); cout<<"vector capacity "<<v.capacity()*sizeof(U)<<" bytes\n";}auto z=sorted_pair(g);cout<<"c2 "<<z.cost<<"\n";}
 return 0;
}
