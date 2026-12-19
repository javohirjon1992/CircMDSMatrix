"""Verified XOR straight-line programs: local direct, Paar-style and a distance-guided heuristic."""
from collections import Counter
from itertools import combinations
import random
def verify(rows,N,gates,outputs):
 forms=[1<<i for i in range(N)];depth=[0]*N
 for a,b in gates:
  if not (0<=a<len(forms) and 0<=b<len(forms)):raise ValueError('non-topological circuit')
  forms.append(forms[a]^forms[b]);depth.append(1+max(depth[a],depth[b]))
 if [forms[i] if i>=0 else 0 for i in outputs]!=list(rows):raise ValueError('SLP verification failed')
 return dict(xors=len(gates),depth=max([depth[i] for i in outputs if i>=0],default=0),verified=True)
def optimize(rows,N,seed=None,cap=None,style='paar'):
 rng=random.Random(seed)
 gates=[];forms=[1<<i for i in range(N)];depth=[0]*N;lookup={f:i for i,f in enumerate(forms)}
 E=[{i for i in range(N) if v>>i&1} for v in rows]
 def add(a,b):
  v=forms[a]^forms[b]
  if v in lookup:return lookup[v]
  j=len(forms);forms.append(v);depth.append(1+max(depth[a],depth[b]));gates.append([a,b]);lookup[v]=j;return j
 if style!='direct':
  while True:
   counts=Counter(pair for e in E for pair in combinations(sorted(e),2) if cap is None or 1+max(depth[pair[0]],depth[pair[1]])<=cap)
   if not counts:break
   candidates=[p for p,c in counts.items() if c>1]
   if not candidates:break
   if style=='paar':
    best=max(counts[p] for p in candidates);choices=[p for p in candidates if counts[p]==best]
   else:
    # Distance-guided upper bound: use known representations, not the original BP search.
    def score(p):
     a,b=p;f=forms[a]^forms[b]
     distances=[min(len(e)-int(a in e and b in e),1 if target==f else 2 if (target^f) in lookup else N+1) for e,target in zip(E,rows)]
     return (sum(distances),-sum(d*d for d in distances))
    best=min(score(p) for p in candidates);choices=[p for p in candidates if score(p)==best]
   p=sorted(choices)[0] if seed is None else rng.choice(sorted(choices));a,b=p;j=add(a,b)
   for k,e in enumerate(E):
    if a in e and b in e:E[k]=(e-{a,b})^{j}
    if style!='paar':
     target=rows[k]
     if target in lookup:E[k]={lookup[target]}
     elif (target^forms[j]) in lookup and len(E[k])>2:E[k]={j,lookup[target^forms[j]]}
 outs=[]
 for e in E:
  e=set(e)
  if not e:outs.append(-1);continue
  while len(e)>1:
   a,b=sorted(e,key=lambda i:(depth[i],i))[:2]
   e=(e-{a,b})^{add(a,b)}
  outs.append(next(iter(e)) if e else -1)
 v=verify(rows,N,gates,outs);return dict(**v,inputs=N,gates=gates,outputs=outs,style=style,seed=seed,intermediate_depth_cap=cap)
def direct(rows,N):
 # The unshared model deliberately does not reuse even duplicate intermediate nodes.
 gates=[];outputs=[]
 for f in rows:
  es=[i for i in range(N) if f>>i&1]
  if not es:outputs.append(-1);continue
  while len(es)>1:
   a,b=es[:2];j=N+len(gates);gates.append([a,b]);es=[j]+es[2:]
  outputs.append(es[0])
 return dict(**verify(rows,N,gates,outputs),inputs=N,gates=gates,outputs=outputs,style='direct')
def verilog(slp,name):
 n=slp['inputs'];g=slp['gates'];out=slp['outputs']
 def sig(i):return "1'b0" if i<0 else f'x[{i}]' if i<n else f't[{i-n}]'
 z=[f'module {name}(input wire [{n-1}:0] x, output wire [{len(out)-1}:0] y);']
 if g:z.append(f'wire [{len(g)-1}:0] t;')
 for i,(a,b) in enumerate(g):z.append(f'assign t[{i}] = {sig(a)} ^ {sig(b)};')
 for i,v in enumerate(out):z.append(f'assign y[{i}] = {sig(v)};')
 return '\n'.join(z+['endmodule',''])
