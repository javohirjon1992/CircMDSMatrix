"""Matched heuristic schedules for both directions; all masks and certificates verified."""
import csv,json,sys,random,statistics,itertools,gzip,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'src'))
from field import GF,matrix,binary_rows,rd,roundtrips,verify_aes_kat,trail_bounds
from circuits import optimize,direct,verify,verilog

def worker(m,out):
 t=time.perf_counter()
 name=m['name'];g=GF(int(m['polynomial'],0));A=matrix([int(x,0) for x in m['row']],m['kind']);AI=g.invert(A)
 assert all(v[-1] for v in g.minors(A)) and all(v[-1] for v in g.minors(AI))
 assert all(v[-1] for v in g.minors(list(map(list,zip(*A)))))
 config=[('paar',None,None,'deterministic')]+[('paar',i,None,'randomized') for i in range(1,61)]+[('paar',i,c,'depth') for c in [2,3,4,5,6,None] for i in range(1,101)]+[('distance',i,None,'distance') for i in [None,*range(1,6)]]
 data=[];summary=[];bestall={}
 ident=name.replace('-','_')
 for direction,M in [('forward',A),('inverse',AI)]:
  rows=binary_rows(g,M);d=direct(rows,32);assert d['xors']==sum(v.bit_count()-1 for v in rows)
  results=[];best=None
  path=out/f'{ident}_{direction}_all.jsonl.gz'
  with gzip.open(path,'wt',encoding='utf-8') as f:
   for i,(s,seed,cap,group) in enumerate(config):
    r=optimize(rows,32,seed,cap,s)
    assert verify(rows,32,r['gates'],r['outputs'])['verified']
    line=dict(matrix=name,direction=direction,run=i,group=group,style=s,seed=seed,cap=cap,xors=r['xors'],depth=r['depth'],verified=True)
    data.append(line);results.append(line)
    f.write(json.dumps(dict(line,inputs=32,gates=r['gates'],outputs=r['outputs']),separators=(',',':'))+'\n')
    if best is None or (r['xors'],r['depth'])<(best['xors'],best['depth']):best=r
  for tag,slp in [('direct',d),('best',best)]:
   (out/f'{ident}_{direction}_{tag}.json').write_text(json.dumps(slp))
   module=f'mds_{ident}_{direction}_{tag}'
   (out/f'{module}.v').write_text(verilog(slp,module))
   tb=[f'module testbench; reg [31:0] x; wire [31:0] y; {module} dut(x,y); integer i; initial begin']
   for i in range(32):
    v=sum(((row>>i)&1)<<j for j,row in enumerate(rows))
    tb.append(f"x=32'h{1<<i:08x}; #1; if(y!==32'h{v:08x}) $fatal(1,\"basis {i}\");")
   tb.extend(['$display("PASS"); $finish; end endmodule'])
   (out/f'tb_{module}.v').write_text('\n'.join(tb)+'\n')
  pts=sorted({(r['xors'],r['depth']) for r in results})
  p=[x for x in pts if not any(y!=x and y[0]<=x[0] and y[1]<=x[1] for y in pts)]
  bestall[direction]=best
  for group in ['all','deterministic','randomized','depth','distance']:
   r=[x for x in results if group=='all' or x['group']==group];v=[x['xors'] for x in r];dep=[x['depth'] for x in r]
   b=min(r,key=lambda z:(z['xors'],z['depth']))
   summary.append(dict(matrix=name,direction=direction,group=group,n=len(r),direct=d['xors'],min=min(v),max=max(v),mean=statistics.mean(v),sd=statistics.pstdev(v),best_depth=b['depth'],depth_min=min(dep),depth_max=max(dep),depth_mean=statistics.mean(dep),depth_sd=statistics.pstdev(dep),pareto=str(p) if group=='all' else ''))
 # Independent matrix-vector and inverse circuit tests on all basis vectors plus 10000 random states.
 def evalm(B,x):
  rr=binary_rows(g,B);return sum(((r&x).bit_count()%2)<<j for j,r in enumerate(rr))
 def ev(s,x):
  z=[(x>>i)&1 for i in range(32)]
  for a,b in s['gates']:z.append(z[a]^z[b])
  return sum((z[k] if k>=0 else 0)<<j for j,k in enumerate(s['outputs']))
 rng=random.Random(20261218)
 for x in [1<<i for i in range(32)]+[rng.getrandbits(32) for _ in range(10000)]:
  y=ev(bestall['forward'],x); assert ev(bestall['inverse'],y)==x
 # related differentials: verify independently for both A and A^-1, inverse relation preserves counts
 rd1=rd(g,A);rd2=rd(g,AI);assert rd1['pairs']==rd2['pairs'] and rd1['triples']==rd2['triples']
 (out/f'{ident}_rd_forward.json').write_text(json.dumps(rd1))
 (out/f'{ident}_rd_inverse.json').write_text(json.dumps(rd2))
 print(name,'completed in',round(time.perf_counter()-t,2),'s',flush=True)
 return data,summary,dict(matrix=name,forward_min=bestall['forward']['xors'],inverse_min=bestall['inverse']['xors'],total_separate=bestall['forward']['xors']+bestall['inverse']['xors'],forward_depth=bestall['forward']['depth'],inverse_depth=bestall['inverse']['depth'],rd_pairs=rd1['pairs'],rd_triples=rd1['triples'],mds=True,mds_inverse=True,differential_branch=5,linear_branch=5,basis_checks=32,random_roundtrips=10000)
def write(path,rows):
 with open(path,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
 out=Path(sys.argv[1]).resolve();out.mkdir(parents=True,exist_ok=True);cert=out/'certificates';cert.mkdir(exist_ok=True)
 cfg=json.loads((ROOT/'config.json').read_text());assert verify_aes_kat()
 start=time.perf_counter()
 with ProcessPoolExecutor(max_workers=3) as ex:
  results=list(ex.map(worker,cfg['matrices'],itertools.repeat(cert)))
 write(out/'matched_slp_runs.csv',[i for r in results for i in r[0]])
 write(out/'matched_slp_statistics.csv',[i for r in results for i in r[1]])
 write(out/'matched_matrix_summary.csv',[r[2] for r in results])
 (out/'active_sbox_bounds.json').write_text(json.dumps(trail_bounds(10)))
 (out/'matched_execution.json').write_text(json.dumps({'elapsed_wall_s':time.perf_counter()-start,'workers':3,'run_records':sum(len(r[0]) for r in results),'aes_kat':True}))
