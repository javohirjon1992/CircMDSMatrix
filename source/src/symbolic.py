"""Symbolic and numerical criterion certificates with no CAS dependency."""
import itertools, csv
def add(A,B):return A^B
def mul(A,B):
 C=set()
 for a,b in A:
  for c,d in B:
   t=(a+c,b+d)
   if t in C:C.remove(t)
   else:C.add(t)
 return C
def polystr(P):
 def term(a,b):return ('a'+(f'^{a}' if a>1 else '') if a else '')+('b'+(f'^{b}' if b>1 else '') if b else '') or '1'
 return '+'.join(term(a,b) for a,b in sorted(P,reverse=True)) or '0'
def symbolic(out):
 r=[{(0,0)},{(0,0)},{(1,0)},{(0,1)}]
 M=[[r[(j-i)%4] for j in range(4)] for i in range(4)]
 rows=[]
 for k in range(1,5):
  for R in itertools.combinations(range(4),k):
   for C in itertools.combinations(range(4),k):
    s=set()
    for perm in itertools.permutations(C):
     z={(0,0)}
     for i,j in zip(R,perm):z=mul(z,M[i][j])
     s^=z
    rows.append(dict(order=k,rows=' '.join(map(str,R)),columns=' '.join(map(str,C)),polynomial=polystr(s)))
 with open(out/'symbolic_69_minors.csv','w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
 return dict(minors=len(rows),distinct=len({r['polynomial'] for r in rows}))
def nonredundancy(g):
 names=['a!=0','b!=0','a!=1','b!=1','a!=b','ab!=1','a!=b^2','b!=a^2','Q1!=0','Q2!=0','Q3!=0','Q4!=0'];cnt=[0]*12;valid=0
 for a in range(g.q):
  for b in range(g.q):
   a2,b2=g.m(a,a),g.m(b,b)
   flags=[a!=0,b!=0,a!=1,b!=1,a!=b,g.m(a,b)!=1,a!=b2,b!=a2,bool(a2^g.m(a,b2)^a^1),bool(a2^g.m(b2,b)^b^1),bool(g.m(a2,b)^b2^b^1),bool(g.m(a2,a)^a^b2^1)]
   if all(flags):valid+=1
   if flags.count(False)==1:cnt[flags.index(False)]+=1
 return dict(valid_pairs=valid,unique_violation_counts=dict(zip(names,cnt)))
