"""Independent NumPy cost-table, polynomial enumeration, full minor and census audit."""
import csv,json,sys,itertools,collections,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
from concurrent.futures import ProcessPoolExecutor

def mul(a,b,f):
 z=0;n=f.bit_length()-1
 while b:
  if b&1:z^=a
  b>>=1;a<<=1
  if a>>n:a^=f
 return z
def gcdpoly(a,b):
 while b:
  while a.bit_length()>=b.bit_length():a^=b<<(a.bit_length()-b.bit_length())
  a,b=b,a
 return a
def inverse(a,f):
 u,v=a,f;g,h=1,0
 while u!=1:
  j=u.bit_length()-v.bit_length()
  if j<0:u,v=v,u;g,h=h,g;j=-j
  u^=v<<j;g^=h<<j
 while g.bit_length()>=f.bit_length():g^=f<<(g.bit_length()-f.bit_length())
 return g
def polys():
 # Independently sieve monic odd candidates by polynomial multiplication of irreducible lower-degree factors.
 def polymul(a,b):
  r=0
  while b:
   if b&1:r^=a
   a<<=1;b>>=1
  return r
 ps={1:[3]}
 for n in range(2,17):
  comp=set()
  for d in range(1,n//2+1):
   for a in ps[d]:
    for b in range((1<<(n-d))|1,1<<(n-d+1),2):comp.add(polymul(a,b))
  ps[n]=[f for f in range((1<<n)|1,1<<(n+1),2) if f not in comp]
 return ps
def cost_table(f,n):
 q=1<<n
 # Parallel columns as residues of x^j*a. np.bitwise_count independently counts set bits.
 a=np.arange(q,dtype=np.uint32)
 c=np.zeros(q,dtype=np.int16)
 for j in range(n):
  c+=np.bitwise_count(a)
  a=(a<<1)^np.where(a&(q>>1),f,0).astype(np.uint32)
 c-=n;c[0]=0
 return c
def det(M,f):
 k=len(M);r=0
 for p in itertools.permutations(range(k)):
  v=1
  for i,j in enumerate(p):v=mul(v,int(M[i][j]),f)
  r^=v
 return r
def circ(r):return [[r[(j-i)%4] for j in range(4)] for i in range(4)]
def mds(r,f):
 M=circ(r)
 for k in range(1,5):
  for R in itertools.combinations(range(4),k):
   for C in itertools.combinations(range(4),k):
    if not det([[M[i][j] for j in C] for i in R],f):return False
 return True
def check_degree(data):
 n,pols,reference=data;res=[]
 for f in pols:
  c=cost_table(f,n)
  a=int(np.argmin(c[2:]))+2;iv=inverse(a,f)
  cc=c.copy();cc[[0,1,a,iv]]=32767
  b=int(np.argmin(cc));c2=int(c[a]+c[b]);old=reference[f];W=int(old['Sigma_min']);x,y=int(old['witness_a'],0),int(old['witness_b'],0)
  assert c2==int(old['c2']) and int(c[a])==int(old['c_star']), (n,f,c2,old)
  assert c[x]+c[y]==W and mds([1,1,x,y],f)
  assert W<c2+int(c[a])
  if W>c2:
   low=np.flatnonzero((c<W-int(c[a]))&(np.arange(len(c))>=2))
   for u,v in itertools.combinations(low,2):
    if c[u]+c[v]<W:assert not mds([1,1,int(u),int(v)],f)
  m1=mds([1,1,4,inverse(2,f)],f);m2=mds([1,1,2,inverse(4,f)],f)
  assert m1==(f not in (0x1f,0x29)) and m2==(f not in (0x1f,0x25))
  hist=tuple(np.bincount(c[1:]).tolist())
  res.append((f,int(c[a]),c2,W,int(m1),int(m2),hist))
 print('independent degree',n,len(res),flush=True);return res
def mul_table(f):
 a=np.arange(256,dtype=np.uint16)[:,None];b=np.arange(256,dtype=np.uint16)[None,:]
 r=np.zeros((256,256),dtype=np.uint16)
 for j in range(8):
  r ^= np.where(b&1,a,0).astype(np.uint16);b>>=1;a=(a<<1)^np.where(a&128,f,0).astype(np.uint16)
 return r

def test_degree8(f):
 T=mul_table(f);a=np.arange(256,dtype=np.uint16)[:,None];b=np.arange(256,dtype=np.uint16)[None,:];o=np.ones((1,1),np.uint16)
 A=circ([o,o,a,b]);valid=np.ones((256,256),bool)
 for k in range(1,5):
  for R in itertools.combinations(range(4),k):
   for C in itertools.combinations(range(4),k):
    d=np.zeros((256,256),np.uint16)
    for p in itertools.permutations(C):
     z=o
     for i,j in zip(R,p):z=T[z,A[i][j]]
     d^=z
    valid &= d!=0
 a2=T[a,a];b2=T[b,b]
 flags=np.array([np.broadcast_to(z,(256,256)) for z in [a!=0,b!=0,a!=1,b!=1,a!=b,T[a,b]!=1,a!=b2,b!=a2,(a2^T[a,b2]^a^1)!=0,(a2^T[b2,b]^b^1)!=0,(T[a2,b]^b2^b^1)!=0,(T[a2,a]^a^b2^1)!=0]])
 assert np.array_equal(np.all(flags,axis=0),valid)
 counts=np.sum((np.sum(~flags,axis=0)==1)[None,:,:]&~flags,axis=(1,2)).tolist()
 c=cost_table(f,8)
 allowed=np.flatnonzero((c<=16)&(np.arange(256)>0)).tolist();candidates=[];good=[]
 def rec(r,remaining):
  if len(r)==4:
   if tuple(r)!=min(tuple(r[i:]+r[:i]) for i in range(4)):return
   candidates.append(r)
   if mds(r,f):good.append(r)
   return
  for x in allowed:
   if c[x]<=remaining:rec(r+[x],remaining-int(c[x]))
 rec([],16)
 return dict(f_hex=hex(f),pairs=65536,mds_pairs=int(valid.sum()),unique_failures=counts,canonical=len(candidates),mds=len(good),rows=good)
if __name__=='__main__':
 out=Path(sys.argv[1]);ref={int(r['f_hex'],0):r for r in csv.DictReader(open(ROOT/'reference/original_per_basis_minima_4_16.csv'))}
 ps=polys();assert set(f for n in range(4,17) for f in ps[n])==set(ref)
 with ProcessPoolExecutor(max_workers=3) as ex:
  allr=list(ex.map(check_degree,[(n,ps[n],ref) for n in range(4,17)]))
  d8=list(ex.map(test_degree8,ps[8]))
 basis={r[0]:r for group in allr for r in group}
 for f,r in basis.items():
  rf=int(bin(f)[2:][::-1],2)
  assert r[1:4]==basis[rf][1:4] and r[6]==basis[rf][6]
 pairs=sum(v['pairs'] for v in d8);can=sum(v['canonical'] for v in d8);nr=sum(v['mds'] for v in d8)
 assert all(v['mds_pairs']==62496 for v in d8)
 actual={ (int(v['f_hex'],0),*(int(v[f'u{i}'],0) for i in range(4))) for v in csv.DictReader(open(out/'census8.csv'))}
 computed={(int(v['f_hex'],0),*row) for v in d8 for row in v['rows']}
 assert actual==computed
 result=dict(bases=len(basis),exact_certified=sum(r[3]<r[2]+r[1] for r in basis.values()),equal_c2=sum(r[2]==r[3] for r in basis.values()),trinomials=sum(f.bit_count()==3 for f in basis),criterion_pairs=pairs,canonical=can,mds_classes=nr,reciprocal_cost_histograms=True,mono_exceptions_verified=True,detail=[{k:v for k,v in r.items() if k!='rows'} for r in d8])
 (out/'independent_audit.json').write_text(json.dumps(result,indent=2))
 print({k:v for k,v in result.items() if k!='detail'},flush=True)
