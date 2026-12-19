"""GF(2^n), independent determinant, RD, binary maps, and functional tests."""
import itertools, numpy as np
def parse(x): return int(x,0) if isinstance(x,str) else int(x)
def mul(a,b,f):
 n=f.bit_length()-1; q=1<<n; r=0
 while b:
  if b&1:r^=a
  b>>=1;a<<=1
  if a&q:a^=f
 return r
def gcd(a,b):
 while b:
  while a and a.bit_length()>=b.bit_length():a^=b<<(a.bit_length()-b.bit_length())
  a,b=b,a
 return a
def irreducible(f):
 n=f.bit_length()-1
 if n<2 or not f&1:return False
 a=2
 for k in range(1,n+1):
  a=mul(a,a,f)
  if k<=n//2 and gcd(a^2,f)!=1:return False
 return a==2
class GF:
 def __init__(self,f):
  self.f=parse(f);self.n=self.f.bit_length()-1;self.q=1<<self.n
  if not irreducible(self.f):raise ValueError(f"reducible polynomial: {self.f:#x}")
  self.T=None
  if self.n<=8:
   self.T=np.array([[mul(a,b,self.f) for b in range(self.q)] for a in range(self.q)],dtype=np.int32)
   self.inv=np.zeros(self.q,dtype=np.int32)
   for a in range(1,self.q):self.inv[a]=np.flatnonzero(self.T[a]==1)[0]
 def m(self,a,b):return int(self.T[a,b]) if self.T is not None else mul(int(a),int(b),self.f)
 def inverse(self,a):
  if a==0:raise ZeroDivisionError
  if self.T is not None:return int(self.inv[a])
  r,e,b=1,self.q-2,a
  while e:
   if e&1:r=self.m(r,b)
   e>>=1;b=self.m(b,b)
  return r
 def det(self,M):
  # Independent recursive Laplace expansion, valid in characteristic 2.
  if len(M)==1:return int(M[0][0])
  s=0
  for k,a in enumerate(M[0]):
   if a:s^=self.m(a,self.det([row[:k]+row[k+1:] for row in M[1:]]))
  return s
 def minors(self,M):
  return [(k,R,C,self.det([[M[i][j] for j in C] for i in R])) for k in range(1,5) for R in itertools.combinations(range(4),k) for C in itertools.combinations(range(4),k)]
 def cost(self,a):
  return 0 if not a else sum(self.m(a,1<<j).bit_count() for j in range(self.n))-self.n
 def invert(self,M):
  A=[list(row)+[int(i==j) for j in range(4)] for i,row in enumerate(M)]
  for j in range(4):
   p=next((i for i in range(j,4) if A[i][j]),None)
   if p is None:raise ValueError("singular matrix")
   A[j],A[p]=A[p],A[j];iv=self.inverse(A[j][j]);A[j]=[self.m(iv,x) for x in A[j]]
   for i in range(4):
    if i!=j:
     a=A[i][j];A[i]=[x^self.m(a,y) for x,y in zip(A[i],A[j])]
  return [r[4:] for r in A]
def matrix(row,kind='circulant'):
 if len(row)!=4:raise ValueError('row must have four elements')
 if kind not in ('circulant','hadamard'):raise ValueError('unknown matrix kind')
 return [[row[i^j if kind=='hadamard' else (j-i)%4] for j in range(4)] for i in range(4)]
def binary_rows(g,M):
 cols=[]
 for j in range(4):
  for k in range(g.n):
   cols.append(sum(g.m(M[i][j],1<<k)<<(i*g.n) for i in range(4)))
 return [sum(((col>>i)&1)<<j for j,col in enumerate(cols)) for i in range(4*g.n)]
def mv(g,M,v):return [__import__('functools').reduce(int.__xor__,(g.m(a,b) for a,b in zip(row,v)),0) for row in M]
def rd(g,M,limit=1000000):
 if g.T is None:raise ValueError('RD supported for n<=8 (exact field tables)')
 T,inv,q=g.T,g.inv,g.q
 I=np.eye(4,dtype=int);Z=np.zeros((4,4),dtype=int);M=np.array(M,dtype=int)
 P=[np.hstack((I,Z)),np.hstack((Z,I)),np.hstack((I,I))]
 Q=[np.hstack((M,Z)),np.hstack((Z,M)),np.hstack((M,M))]
 A=[];B=[]
 for p in itertools.product(range(3),repeat=4):
  A.append(np.array([P[p[i]][i] for i in range(4)]));B.append(np.array([Q[p[i]][i] for i in range(4)]))
 lines=set();dims={}
 for a in A:
  for b in B:
   R=np.vstack((a,b));s=0;piv=[]
   for j in range(8):
    nz=np.flatnonzero(R[s:,j])
    if not len(nz):continue
    k=s+nz[0];R[[s,k]]=R[[k,s]]
    R[s]=T[inv[R[s,j]],R[s]]
    fac=R[:,j].copy();fac[s]=0
    R^=T[fac[:,None],R[s][None,:]];piv.append(j);s+=1
    if s==8:break
   free=[j for j in range(8) if j not in piv]
   if not free:continue
   N=np.zeros((len(free),8),dtype=int)
   for k,j in enumerate(free):N[k,j]=1;N[k,piv]=R[:s,j]
   if not np.any(N[:,:4]) or not np.any(N[:,4:]) or np.array_equal(N[:,:4],N[:,4:]):continue
   d=len(free);dims[d]=dims.get(d,0)+1
   if (q**d-1)//(q-1)>limit:raise RuntimeError('RD projective line budget exceeded, no result claimed')
   # Every projective coefficient vector is uniquely normalized at its first nonzero coordinate.
   for first in range(d):
    for rest in itertools.product(range(q),repeat=d-first-1):
     coeff=(0,)*first+(1,)+rest
     v=np.bitwise_xor.reduce(T[np.array(coeff)[:,None],N],axis=0)
     u,w=v[:4],v[4:]
     if not np.any(u) or not np.any(w) or np.array_equal(u,w):continue
     v=T[inv[v[np.flatnonzero(v)[0]]],v]
     lines.add(tuple(map(int,v)))
 ordered=len(lines)*(q-1)
 assert ordered%6==0
 return dict(pairs=ordered//2,triples=ordered//6,ordered_projective_lines=len(lines),dimensions=dims,normalized_lines=[list(z) for z in sorted(lines)],patterns=6561)
def sboxes():
 g=GF(0x11b);s=[]
 for a in range(256):
  z=g.inverse(a) if a else 0
  v=z
  for k in range(1,5):v^=((z<<k)|(z>>(8-k)))&255
  s.append(v^0x63)
 s=np.array(s,dtype=np.uint8)
 return s,np.argsort(s).astype(np.uint8)
def expand_keys(keys,s):
 w=[keys[:,4*i:4*i+4].copy() for i in range(4)];rcon=1
 for i in range(4,44):
  t=w[-1].copy()
  if i%4==0:
   t=s[np.roll(t,-1,axis=1)];t[:,0]^=rcon;rcon=mul(rcon,2,0x11b)
  w.append(w[-4]^t)
 return [np.concatenate(w[4*i:4*i+4],axis=1) for i in range(11)]
SHIFT=[4*((c+r)%4)+r for c in range(4) for r in range(4)]
ISHIFT=np.argsort(SHIFT)
def mix(g,x,M):
 a=x.reshape(-1,4,4);z=np.zeros_like(a)
 for i in range(4):
  for j in range(4):z[:,:,i]^=g.T[M[i][j],a[:,:,j]].astype(np.uint8)
 return z.reshape(-1,16)
def aes_like(g,M,plain,keys,dec=False):
 if g.n!=8:raise ValueError('AES topology is for eight-bit words only')
 s,si=sboxes();rk=expand_keys(keys,s);x=plain.copy()
 if not dec:
  x^=rk[0]
  for r in range(1,11):
   x=s[x][:,SHIFT]
   if r!=10:x=mix(g,x,M)
   x^=rk[r]
 else:
  Mi=g.invert(M)
  for r in range(10,0,-1):
   x^=rk[r]
   if r!=10:x=mix(g,x,Mi)
   x=si[x[:,ISHIFT]]
  x^=rk[0]
 return x
def verify_aes_kat():
 g=GF(0x11b);M=matrix([2,3,1,1]);p=np.array([list(bytes.fromhex('00112233445566778899aabbccddeeff'))],dtype=np.uint8);k=np.array([list(bytes.fromhex('000102030405060708090a0b0c0d0e0f'))],dtype=np.uint8)
 c=aes_like(g,M,p,k)
 assert bytes(c[0]).hex()=='69c4e0d86a7b0430d8cdb78070b4c55a'
 assert np.array_equal(aes_like(g,M,c,k,True),p)
 return bytes(c[0]).hex()
def roundtrips(g,M,count,seed):
 rng=np.random.default_rng(seed)
 p=rng.integers(0,256,(count,16),dtype=np.uint8);k=rng.integers(0,256,(count,16),dtype=np.uint8)
 c=aes_like(g,M,p,k);return int(np.sum(np.all(aes_like(g,M,c,k,True)==p,axis=1)))
def trail_bounds(rounds=10):
 # Exact minimum over relaxed truncated MDS transitions; separable min-plus across four columns.
 weights=np.array([i.bit_count() for i in range(16)])
 valid=np.array([[(i==0 and j==0) or (i!=0 and j!=0 and weights[i]+weights[j]>=5) for j in range(16)] for i in range(16)])
 masks=np.arange(65536,dtype=np.uint32);shift=np.zeros_like(masks)
 for i,j in enumerate(SHIFT):shift|=((masks>>j)&1)<<i
 inverse=np.argsort(shift);flatweights=np.array([int(x).bit_count() for x in masks],dtype=np.int32)
 dp=flatweights.copy();dp[0]=1000000;out=[int(dp.min())]
 for r in range(1,rounds):
  z=dp[inverse].reshape((16,)*4)
  for axis in range(4):
   y=np.moveaxis(z,axis,0)
   z=np.moveaxis(np.stack([np.min(y[valid[:,j]],axis=0) for j in range(16)]),0,axis)
  dp=z.reshape(-1)+flatweights;dp[0]=1000000;out.append(int(dp.min()))
 return out
