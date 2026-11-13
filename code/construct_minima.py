#!/usr/bin/env python3
"""Cost-ordered construction from the manuscript (ordinary field circulants).
Input polynomial list is taken from the independently certified census.
Writes all element costs and the first cost-ordered MDS witness per field.
"""
from pathlib import Path
import csv,sys
from linmap import gmul,binary_rows,build
R=Path(__file__).resolve().parents[1]
O=Path(sys.argv[1]) if len(sys.argv)>1 else R/'verification_run/construction'
O.mkdir(parents=True,exist_ok=True)
cert=[]; elements=[]
for rec in csv.DictReader((R/'data/census/fields.csv').open()):
 f=int(rec['polynomial'],16)
 def mul(a,b):return gmul(a,b,f)
 def criterion(a,b):
  aa=mul(a,a);bb=mul(b,b)
  return (a not in (0,1) and b not in (0,1) and a!=b and mul(a,b)!=1 and a!=bb and b!=aa
   and aa^mul(a,bb)^a^1!=0 and aa^mul(b,bb)^b^1!=0
   and mul(aa,b)^bb^b^1!=0 and mul(aa,a)^a^bb^1!=0)
 costs={a:sum(mul(a,1<<j).bit_count() for j in range(8))-8 for a in range(1,256)}
 elements += [{'polynomial':f'{f:03X}','element':f'{a:02X}','cost':c} for a,c in costs.items()]
 cstar=min(costs[a] for a in range(2,256)); cheap={a for a in range(2,256) if costs[a]==cstar}
 assert all(mul(a,b)==1 for a in cheap for b in cheap if a!=b)
 pairs=sorted((costs[a]+costs[b],a,b) for a in range(2,256) for b in range(2,256) if a!=b and mul(a,b)!=1)
 c2=pairs[0][0];lower=min(c2,3*cstar+1)
 cost,a,b=next(t for t in pairs if criterion(t[1],t[2]))
 assert cost==lower==int(rec['sigma_min'])
 binary=binary_rows(build('circulant',[1,1,a,b]),f)
 assert sum(x.bit_count() for x in binary)-32==4*cost+96
 cert.append({'polynomial':f'{f:03X}','c_star':cstar,'c_two':c2,'lower_bound':lower,'a':f'{a:02X}','b':f'{b:02X}','sigma':cost,'direct_xor':4*cost+96})
for name,rows in [('element_costs.csv',elements),('constructed_minima.csv',cert)]:
 with (O/name).open('w',newline='') as out:
  writer=csv.DictWriter(out,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
print(f'Certified {len(cert)} minimum-cost witnesses; {len(elements)} element costs.')
