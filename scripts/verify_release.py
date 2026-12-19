#!/usr/bin/env python3
"""Offline, dependency-free checks of captured mathematical and circuit certificates.

Recomputes each recorded witness cost and twelve MDS predicates, every saved
SLP output mask and gate depth, RD line validity, and CSV/JSON consistency.
The independent full field-table/pair enumeration remains run_reproduction.sh.
"""
import argparse
import collections
import csv
import gzip
import itertools
import json
import operator
from functools import reduce
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
def read(p):
    with p.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
def obj(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))
def mul(a,b,f):
    q=1<<(f.bit_length()-1); z=0
    while b:
        if b&1: z ^= a
        b >>= 1
        a <<= 1
        if a&q: a ^= f
    return z
def cost(a,f):
    n=f.bit_length()-1; q=1<<n; total=0
    for _ in range(n):
        total+=a.bit_count()
        a <<= 1
        if a&q:a ^= f
    return total-n
def criterion(a,b,f):
    aa,bb=mul(a,a,f),mul(b,b,f)
    return all((a,b,a^1,b^1,a^b,mul(a,b,f)^1,a^bb,b^aa,
                aa^mul(a,bb,f)^a^1,aa^mul(bb,b,f)^b^1,
                mul(aa,b,f)^bb^b^1,mul(aa,a,f)^a^bb^1))
def binary_rows(A,f):
    cols=[sum(mul(A[i][j],1<<k,f)<<(8*i) for i in range(4))
          for j in range(4) for k in range(8)]
    return [sum(((col>>i)&1)<<j for j,col in enumerate(cols)) for i in range(32)]
def inverse_rows(rows):
    a=list(rows); b=[1<<i for i in range(32)]
    for j in range(32):
        p=next(i for i in range(j,32) if a[i]&(1<<j))
        a[j],a[p]=a[p],a[j]; b[j],b[p]=b[p],b[j]
        for i in range(32):
            if i!=j and a[i]&(1<<j):
                a[i]^=a[j];b[i]^=b[j]
    assert a==[1<<i for i in range(32)]
    return b
def verify_slp(z,expected):
    assert z['inputs']==32 and z['verified']
    masks=[1<<i for i in range(32)]; depth=[0]*32
    for a,b in z['gates']:
        assert 0<=a<len(masks) and 0<=b<len(masks)
        masks.append(masks[a]^masks[b])
        depth.append(max(depth[a],depth[b])+1)
    assert len(z['outputs'])==32
    assert all(0<=i<len(masks) for i in z['outputs'])
    assert [masks[i] for i in z['outputs']]==expected
    assert len(z['gates'])==z['xors']
    assert max(depth[i] for i in z['outputs'])==z['depth']
def apply(rows,v):
    x=sum(a<<(8*i) for i,a in enumerate(v))
    y=sum(((r&x).bit_count()%2)<<i for i,r in enumerate(rows))
    return [(y>>(8*i))&255 for i in range(4)]
def verify_rd(z,rows):
    lines=z['normalized_lines']
    assert len({tuple(x) for x in lines})==len(lines)==z['ordered_projective_lines']
    assert z['pairs']*2==z['triples']*6==len(lines)*255
    for v in lines:
        assert len(v)==8 and next(x for x in v if x)==1
        a,b=v[:4],v[4:]
        assert any(a) and any(b) and a!=b
        for u,w in [(a,b),(apply(rows,a),apply(rows,b))]:
            assert all(x==0 or y==0 or x==y for x,y in zip(u,w))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,default=ROOT/'results')
    args=p.parse_args(); d=args.results
    certs=read(d/'linear_certificates.csv')
    ref={int(x['f_hex'],0):x for x in read(ROOT/'source/reference/original_per_basis_minima_4_16.csv')}
    bench={int(x['f_hex'],0):x for x in read(d/'pair_benchmark.csv')}
    assert len(certs)==len(ref)==len(bench)==8795
    found=set(); equal=tri=0
    for x in certs:
        f=int(x['f_hex'],0); n=int(x['n']); c=int(x['c_star']); c2=int(x['c2']); w=int(x['W'])
        a,b=int(x['a'],0),int(x['b'],0); r,t=ref[f],bench[f]
        assert f not in found and 4<=n<=16 and f.bit_length()==n+1
        found.add(f)
        assert criterion(a,b,f) and cost(a,f)+cost(b,f)==w
        assert (w,int(x['X_direct']),int(x['margin']))==(int(r['Sigma_min']),12*n+4*w,c2+c-w)
        assert int(x['X_direct'])==int(r['Xd_min']) and c2==int(r['c2'])
        assert c==int(r['c_star']) and int(x['margin'])>0
        assert c2==int(t['c_linear'])==int(t['c_sorted'])==int(t['c_old']) and w==int(t['W'])
        equal+=w==c2; tri+=f.bit_count()==3
        if f.bit_count()==3: assert w==3
    assert found==set(ref)==set(bench) and (equal,tri)==(8794,31)
    audit=obj(d/'independent_audit.json')
    assert (audit['bases'],audit['exact_certified'],audit['equal_c2'],audit['trinomials'],audit['criterion_pairs'],audit['mds_classes'])==(8795,8795,8794,31,1966080,2540)
    census=read(d/'census8.csv')
    assert len(census)==2540 and len({(x['f_hex'],x['u0'],x['u1'],x['u2'],x['u3']) for x in census})==2540
    assert len({x['f_hex'] for x in census})==30
    assert min(int(x['Xd']) for x in census)==128
    for x in census: assert int(x['Sigma'])<=16 and int(x['Xd'])==96+4*int(x['Sigma'])
    assert sum(int(x['disagreements']) for x in read(d/'criterion8.csv'))==0
    print('PASS: 8,795 witness costs and 12 MDS conditions; 8,794 pair-bound equalities; 31 trinomials; 2,540 census rows.')
    runs={(x['matrix'],x['direction'],int(x['run'])):x for x in read(d/'matched_slp_runs.csv')}
    summary={x['matrix']:x for x in read(d/'matched_matrix_summary.csv')}
    stats={(x['matrix'],x['direction']):x for x in read(d/'matched_slp_statistics.csv') if x['group']=='all'}
    assert len(runs)==8004 and len(summary)==6 and len(stats)==12
    seen=set()
    for m in obj(ROOT/'source/config.json')['matrices']:
        name=m['name']; ident=name.replace('-','_'); f=int(m['polynomial'],0)
        row=list(map(lambda s:int(s,0),m['row']))
        A=[[row[i^j if m['kind']=='hadamard' else (j-i)%4] for j in range(4)] for i in range(4)]
        fw=binary_rows(A,f); inv=inverse_rows(fw); sn=summary[name]
        for direction,expected in [('forward',fw),('inverse',inv)]:
            path=d/'certificates'; prefix=f'{ident}_{direction}'
            values=[]; groups=collections.Counter()
            with gzip.open(path/f'{prefix}_all.jsonl.gz','rt',encoding='utf-8') as ff:
                for line in ff:
                    record=json.loads(line); key=(record['matrix'],record['direction'],record['run'])
                    assert key not in seen and key[:2]==(name,direction)
                    seen.add(key); verify_slp(record,expected)
                    rr=runs[key]
                    assert rr['group']==record['group'] and rr['style']==record['style']
                    assert rr['seed']==('' if record['seed'] is None else str(record['seed']))
                    assert rr['cap']==('' if record['cap'] is None else str(record['cap']))
                    assert (int(rr['xors']),int(rr['depth']))==(record['xors'],record['depth'])
                    assert rr['verified']=='True'
                    values.append((record['xors'],record['depth']));groups[record['group']]+=1
            assert groups=={'deterministic':1,'randomized':60,'depth':600,'distance':6}
            assert len(values)==667
            for tag in ('best','direct'):
                z=obj(path/f'{prefix}_{tag}.json');verify_slp(z,expected)
                if tag=='best':
                    assert (z['xors'],z['depth'])==min(values)
                    assert (z['xors'],z['depth'])==(int(sn[direction+'_min']),int(sn[direction+'_depth']))
                else: assert z['xors']==sum(x.bit_count()-1 for x in expected)
            st=stats[name,direction]; assert int(st['n'])==667 and int(st['min'])==min(values)[0]
            rd=obj(path/f'{ident}_rd_{direction}.json');verify_rd(rd,expected)
            assert (rd['pairs'],rd['triples'])==(int(sn['rd_pairs']),int(sn['rd_triples']))
        assert int(sn['forward_min'])+int(sn['inverse_min'])==int(sn['total_separate'])
        print(f'PASS: {name}: 1,334 circuits, direct/best witnesses and normalized RD lines.')
    assert seen==set(runs)
    print('PASS: all 8,004 SLPs revalidated from gate lists and regenerated binary matrices.')
    print('Note: full lower-bound enumeration and exhaustive RD completeness checks use run_reproduction.sh.')
if __name__=='__main__': main()
