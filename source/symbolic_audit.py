"""Independent polynomial arithmetic certificate for all square minors and cubic irreducibility."""
import sys,csv,itertools,json
from pathlib import Path
from collections import Counter
from src.symbolic import symbolic,mul,polystr
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
result=symbolic(out);assert result=={'minors':69,'distinct':16}
Q=[{(2,0),(1,2),(1,0),(0,0)}, {(2,0),(0,3),(0,1),(0,0)}, {(2,1),(0,2),(0,1),(0,0)}, {(3,0),(1,0),(0,2),(0,0)}]
# A reducible cubic over F2 has a linear factor. Each linear factor gives a substitution.
one={(0,0)};z={(1,0)};zero=set()
subs=[('a=0',zero,z),('a=1',one,z),('b=0',z,zero),('b=1',z,one),('a=b',z,z),('a=b+1',z^one,z)]
rows=[]
def powpoly(x,k):
 r=one
 for _ in range(k):r=mul(r,x)
 return r
for i,q in enumerate(Q,1):
 for name,a,b in subs:
  r=set()
  for u,v in q:r^=mul(powpoly(a,u),powpoly(b,v))
  assert r
  rows.append(dict(Q=i,substitution=name,remainder=polystr(r)))
with open(out/'Q_linear_factor_certificate.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
counts=Counter(x['polynomial'] for x in csv.DictReader(open(out/'symbolic_69_minors.csv')))
assert sorted(counts.values())==sorted([8,4,4,8,8,4,4,4,4,2,2,4,4,4,4,1])
(out/'symbolic_audit.json').write_text(json.dumps(dict(**result,cubic_linear_factor_tests=len(rows),all_nonzero=True,polynomial_multiplicities=counts),indent=2))
print('Verified 69 minors, 16 distinct polynomials, 24 nonzero linear-factor remainders.')
