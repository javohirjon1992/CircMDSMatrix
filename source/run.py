#!/usr/bin/env python3
"""Run the reproducibility suite. Every output is generated, never filled from manuscript values."""
from pathlib import Path
import argparse,csv,datetime as dt,hashlib,json,os,platform,re,shlex,shutil,statistics,subprocess,sys,time
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT/'src'))
from field import GF,matrix,parse,binary_rows,rd,verify_aes_kat,roundtrips,trail_bounds
from symbolic import symbolic,nonredundancy
from plots import make_plots
from circuits import direct,optimize,verify,verilog
import numpy as np
def load(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def write_json(p,d):Path(p).write_text(json.dumps(d,indent=2,ensure_ascii=False),encoding='utf-8')
def rows(p):return list(csv.DictReader(open(p,encoding='utf-8',newline='')))
def csvout(p,rs):
 if not rs:return
 with open(p,'w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def command(cmd,timeout=10):
 try:return subprocess.run(cmd,capture_output=True,text=True,timeout=timeout,errors='replace').stdout.strip()
 except (OSError,subprocess.TimeoutExpired):return ''
def system_info(c):
 raw={}
 if platform.system()=='Windows':
  for key,expr in [('cpu','Get-CimInstance Win32_Processor | Select Name,NumberOfCores,NumberOfLogicalProcessors,MaxClockSpeed | ConvertTo-Json -Compress'),('ram','Get-CimInstance Win32_ComputerSystem | Select TotalPhysicalMemory | ConvertTo-Json -Compress'),('gpu','Get-CimInstance Win32_VideoController | Select Name,AdapterRAM,DriverVersion | ConvertTo-Json -Compress')]:
   raw[key]=command(['powershell','-NoProfile','-Command',expr])
 else:
  raw['cpu']=command(['lscpu']);raw['ram']=Path('/proc/meminfo').read_text().splitlines()[0] if Path('/proc/meminfo').exists() else ''
 try:
  import psutil
  raw['physical_cores']=psutil.cpu_count(logical=False);raw['ram_bytes']=psutil.virtual_memory().total
  freq=psutil.cpu_freq()
  if freq:raw['cpu_frequency_MHz_observed']=dict(current=freq.current,min=freq.min,max=freq.max)
 except ImportError:pass
 raw['gpu_nvidia']=command(['nvidia-smi','--query-gpu=name,memory.total,driver_version','--format=csv,noheader'])
 return dict(utc_timestamp=dt.datetime.now(dt.timezone.utc).isoformat(),os=platform.platform(),architecture=platform.machine(),logical_cpus=os.cpu_count(),processor=platform.processor(),hardware=raw,python=sys.version,numpy=np.__version__,compiler=c['compiler'],compiler_version=command([c['compiler'],'--version']),compiler_flags=c['compiler_flags'],source_hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in list((ROOT/'src').glob('*.*'))+[ROOT/'run.py']},manual_notes=c.get('manual_environment_notes',''),project=c.get('project'),researcher=c.get('researcher'),institution=c.get('institution'))
def compile_program(c,src,out):
 cmd=[c['compiler'],*c['compiler_flags'],str(ROOT/'src'/src),'-o',str(out)]
 print('BUILD:',shlex.join(cmd),flush=True);subprocess.run(cmd,check=True)
def run(cmd):
 print('RUN:',shlex.join(map(str,cmd)),flush=True);subprocess.run(list(map(str,cmd)),check=True)
def compare_ref(out):
 ref=rows(ROOT/'reference'/'original_per_basis_minima_4_16.csv');orig={(int(r['n']),parse(r['f_hex'])):r for r in ref}
 new=rows(out/'per_basis_minima.csv');keys=['weight','c_star','c2','Sigma_min','Xd_min','c2_plus_cstar','certified_by_Thm2','mu_f'];diff=[]
 for r in new:
  q=orig.get((int(r['n']),parse(r['f_hex'])))
  for k in keys:
   if q is None or r[k]!=q[k]:diff.append(dict(n=r['n'],f=r['f_hex'],field=k,computed=r[k],reference=q[k] if q else 'missing'))
 if diff:csvout(out/'survey_differences.csv',diff)
 return dict(total=len(new),certified=sum(r['certified_by_Thm2']=='True' for r in new),c2_equal=sum(r['c2']==r['Sigma_min'] for r in new),trinomials=sum(r['weight']=='3' for r in new),reference_mismatched_fields=len(diff))
def degree_summary(out):
 R=rows(out/'per_basis_minima.csv');data=[]
 for n in sorted({int(r['n']) for r in R}):
  s=[r for r in R if int(r['n'])==n]
  data.append(dict(n=n,bases=len(s),Sigma_min_low=min(int(r['Sigma_min']) for r in s),Sigma_min_high=max(int(r['Sigma_min']) for r in s),Xd_min_low=min(int(r['Xd_min']) for r in s),Xd_min_high=max(int(r['Xd_min']) for r in s),c2_equal=sum(r['Sigma_min']==r['c2'] for r in s),certified=sum(r['certified_by_Thm2']=='True' for r in s),trinomials=sum(r['weight']=='3' for r in s)))
 csvout(out/'degree_summary.csv',data)
def aggregate_validation(out):
 val=rows(out/'validation.csv');criterion=rows(out/'criterion8.csv')
 tot=lambda rs:{k:sum(int(x[k]) for x in rs) for k in ['checked','mds','violations','tight_k0','tight_k1','tight_k2','minimizers']}
 return dict(all=tot(val),degree8=tot([r for r in val if r['n']=='8']),criterion_pairs=sum(int(r['pairs_checked']) for r in criterion),criterion_disagreements=sum(int(r['disagreements']) for r in criterion),criterion_mds_pairs_per_basis=sorted({int(r['mds_pairs']) for r in criterion}))
def census_analysis(out,c,quick):
 rr=rows(out/'census8.csv');results=[];G={}
 for i,r in enumerate(rr):
  f=parse(r['f_hex'])
  if f not in G:G[f]=GF(f)
  g=G[f];M=matrix([parse(r[f'u{x}']) for x in range(4)])
  if c['run_independent_census_minor_check'] and any(x[-1]==0 for x in g.minors(M)):raise ValueError('Independent minor test disagreement')
  if c['run_census_circuits']:
   N=32;b=binary_rows(g,M);q=optimize(b,N);best=q
   for seed in range(1,(0 if quick else c['census_paar_restarts'])+1):
    z=optimize(b,N,seed)
    if (z['xors'],z['depth'])<(best['xors'],best['depth']):best=z
   results.append(dict(**r,paar_det=q['xors'],paar_det_depth=q['depth'],paar_best=best['xors'],paar_best_depth=best['depth']))
  if (i+1)%250==0:print('Census independent/circuit checks',i+1,'/',len(rr),flush=True)
 if not results:return dict(independent_minor_checks=len(rr) if c['run_independent_census_minor_check'] else 0,slp_census_rows=0)
 csvout(out/'census_circuits.csv',results);dx=[int(r['Xd']) for r in results];y=[r['paar_det'] for r in results];yb=[r['paar_best'] for r in results]
 return dict(independent_minor_checks=len(rr) if c['run_independent_census_minor_check'] else 0,slp_census_rows=len(rr),det_pearson=float(np.corrcoef(dx,y)[0,1]),best_pearson=float(np.corrcoef(dx,yb)[0,1]),min_paar_det=min(y),min_paar_best=min(yb),census_seed_count=0 if quick else c['census_paar_restarts'])
def selected(out,c,quick):
 report=[];runrows=[];rdrows=[];extrows=[]; (out/'slp').mkdir();(out/'verilog').mkdir()
 kat=verify_aes_kat();print('FIPS AES-128 KAT:',kat,flush=True)
 rd4=rd(GF(0x13),matrix([1,1,4,9]));assert rd4['pairs']==720;write_json(out/'rd4.json',rd4)
 for m in c['matrices']:
  name=m['name'];ident=re.sub(r'[^A-Za-z0-9_]','_',name)
  if not ident:raise ValueError('matrix name required')
  g=GF(parse(m['polynomial']));row=list(map(parse,m['row']));kind=m.get('kind','circulant')
  if any(not 0<=x<g.q for x in row):raise ValueError('coefficient outside field')
  M=matrix(row,kind);mins=g.minors(M);valid=all(z[-1] for z in mins)
  csvout(out/f'minors_{ident}.csv',[dict(order=k,rows=' '.join(map(str,R)),cols=' '.join(map(str,C)),det=hex(d)) for k,R,C,d in mins])
  if not valid:raise ValueError(f'{name} is not MDS, see minor file')
  N=4*g.n;b=binary_rows(g,M);mi=g.invert(M);bi=binary_rows(g,mi)
  d=direct(b,N);di=direct(bi,N)
  p=optimize(b,N);dist=optimize(b,N,style='distance');invp=optimize(bi,N)
  allslp=[p,dist];arr=[];darr=[]
  def log(s):runrows.append(dict(matrix=name,style=s['style'],seed='' if s.get('seed') is None else s['seed'],cap=s.get('intermediate_depth_cap'),xors=s['xors'],depth=s['depth'],verified=s['verified']))
  log(p);log(dist)
  for seed in range(1,(2 if quick else c['selected_paar_restarts'])+1):
   z=optimize(b,N,seed);arr.append(z['xors']);allslp.append(z);log(z)
  for seed in range(1,(1 if quick else c['distance_guided_restarts'])+1):
   z=optimize(b,N,seed=seed,style='distance');darr.append(z['xors']);allslp.append(z);log(z)
  for cap in ([] if quick else c['depth_study_caps']):
   for seed in range(1,c['depth_study_restarts_per_cap']+1):
    z=optimize(b,N,seed=seed,cap=cap);allslp.append(z);log(z)
  # Optional imported circuits from a published optimizer, verified rather than trusted.
  exdir=ROOT/c.get('external_verified_slp_directory','external_slp')
  for path in sorted(exdir.glob('*.json')) if exdir.exists() else []:
   e=load(path)
   if e.get('matrix')!=name:continue
   v=verify(b,N,e['gates'],e['outputs'])
   z=dict(**v,inputs=N,gates=e['gates'],outputs=e['outputs'],style=e.get('optimizer','external'))
   allslp.append(z);log(z);extrows.append(dict(matrix=name,optimizer=z['style'],file=str(path.name),xors=v['xors'],depth=v['depth'],verified=True))
  best=min(allslp,key=lambda x:(x['xors'],x['depth']))
  for label,z in [('direct',d),('paar',p),('best',best),('inverse_paar',invp)]:
   write_json(out/'slp'/f'{ident}_{label}.json',z);(out/'verilog'/f'{ident}_{label}.v').write_text(verilog(z,'mds_'+ident+'_'+label))
  # Save full declared number of independent key/plaintext pairs, not just one key.
  rt=0;rt_requested=0
  if c['run_aes_like'] and g.n==8:
   rt_requested=min(100,c['aes_like_roundtrips']) if quick else c['aes_like_roundtrips'];rt=roundtrips(g,M,rt_requested,c['seed'])
   if rt!=rt_requested:raise RuntimeError('functional failure')
  rr={'matrix':name,'f':hex(g.f),'kind':kind,'direct_xor':d['xors'],'inverse_direct_xor':di['xors'],'minors_checked':69,'branch_d':5,'branch_l':5,'paar_det':p['xors'],'paar_det_depth':p['depth'],'paar_restart_best':min(arr+[p['xors']]),'paar_restart_mean':statistics.mean(arr) if arr else p['xors'],'paar_restart_sd':statistics.pstdev(arr) if arr else 0,'distance_guided_best':min(darr+[dist['xors']]),'best_verified_xor':best['xors'],'best_verified_depth':best['depth'],'inverse_paar':invp['xors'],'roundtrips_requested':rt_requested,'roundtrips_passed':rt}
  if c['run_rd'] and g.n<=8:
   x=rd(g,M);write_json(out/f'rd_{ident}.json',x);rdrows.append(dict(matrix=name,f=hex(g.f),pairs=x['pairs'],triples=x['triples'],ordered_projective_lines=x['ordered_projective_lines'],patterns=x['patterns']))
  report.append(rr);print('Matrix',name,'direct',d['xors'],'best',best['xors'],'roundtrips',rt,flush=True)
 csvout(out/'selected_matrices.csv',report);csvout(out/'slp_runs.csv',runrows);csvout(out/'related_differentials.csv',rdrows);csvout(out/'external_slp_verified.csv',extrows)
 return dict(aes_kat=kat,rd4_pairs=rd4['pairs'],matrices=len(report),slp_runs=len(runrows),external_circuits=len(extrows),truncated_active_sboxes=trail_bounds(10))
def report(out,c,summary,env):
 def tbl(p,cols):
  if not p.exists():return ''
  rr=rows(p);return '| '+' | '.join(cols)+' |\n|'+'|'.join(['---']*len(cols))+'|\n'+'\n'.join('| '+' | '.join(str(r[k]) for k in cols)+' |' for r in rr)
 text=['# CircMDS research report','Generated UTC: '+env['utc_timestamp'],'Project: '+str(c.get('project','')),'Researcher: '+str(c.get('researcher','')),'Mode: '+summary['mode'],'## Exact algebra and verification','```json',json.dumps(summary['survey'],indent=2),'\n'+json.dumps(summary['validation'],indent=2),'```',tbl(out/'degree_summary.csv',['n','bases','Sigma_min_low','Sigma_min_high','Xd_min_low','Xd_min_high','c2_equal','certified','trinomials']),'## Selected circuits (heuristic upper bounds)',tbl(out/'selected_matrices.csv',['matrix','f','direct_xor','paar_det','paar_restart_best','distance_guided_best','best_verified_xor','best_verified_depth','roundtrips_passed']),'## Related differentials',tbl(out/'related_differentials.csv',['matrix','f','pairs','triples']),'## Experimental environment','OS: '+env['os'],'CPU: '+str(env['processor'] or env['hardware'].get('cpu','')),'Compiler: '+env['compiler_version'],'Flags: '+str(env['compiler_flags']),'Python: '+env['python'],'NumPy: '+env['numpy'],'Actual command and configuration: see environment.json and config_used.json. For the Python optimizers report Python/NumPy, not the C++ compiler.','## Method limitations','The distance-guided method is a different, explicitly labelled heuristic, not the original Boyar–Peralta implementation. Xiang outputs are not fabricated; import real external SLPs with source information and verify them, or omit claims about running that optimizer. New timings concern this run only. Truncated activity bounds are not a complete-cipher security proof.']
 (out/'report.md').write_text('\n\n'.join(text),encoding='utf-8')
def main():
 p=argparse.ArgumentParser();p.add_argument('--config',default=str(ROOT/'config.json'));p.add_argument('--mode',choices=['full','quick','algebra'],default='full');p.add_argument('--output');a=p.parse_args()
 c=load(a.config);quick=a.mode=='quick';out=Path(a.output).resolve() if a.output else ROOT/'results'/dt.datetime.now().strftime('%Y%m%d_%H%M%S_%f');out.mkdir(parents=True,exist_ok=False)
 for k in ['degree_min','degree_max','census_cutoff','selected_paar_restarts','depth_study_restarts_per_cap','distance_guided_restarts','census_paar_restarts','aes_like_roundtrips']:
  if not isinstance(c[k],int) or c[k]<0:raise ValueError(k+' must be nonnegative integer')
 if not 4<=c['degree_min']<=c['degree_max']<=16:raise ValueError('degree range 4..16')
 write_json(out/'config_used.json',c);env=system_info(c);write_json(out/'environment.json',env)
 print('OUTPUT:',out,flush=True)
 start=time.perf_counter();exe=out/('core.exe' if os.name=='nt' else 'core');compile_program(c,'core.cpp',exe)
 t=time.perf_counter();run([exe,'survey',out,c['degree_min'],min(c['degree_max'],8) if quick and c['degree_min']<=8 else c['degree_max']]);survey_time=time.perf_counter()-t
 t=time.perf_counter();run([exe,'validation',out,c['census_cutoff'],0 if quick else 1]);val_time=time.perf_counter()-t
 summary=dict(mode=a.mode,survey=compare_ref(out),validation=aggregate_validation(out),seconds={'survey':survey_time,'validation':val_time},symbolic=symbolic(out),criterion_nonredundancy=nonredundancy(GF(0x11b)))
 degree_summary(out);print('EXACT:',json.dumps(summary['survey']),flush=True)
 if a.mode!='algebra':
  if not quick:
   bf=out/('bf.exe' if os.name=='nt' else 'bf');compile_program(c,'bf.c',bf)
   brute=subprocess.check_output([str(bf),'1','1','4','9'],text=True).strip();print(brute,flush=True)
   if brute!='brute force pairs = 720':raise RuntimeError('brute RD4 mismatch')
   summary['rd4_bruteforce']=brute
  t=time.perf_counter();summary['selected']=selected(out,c,quick);summary['seconds']['selected']=time.perf_counter()-t
  t=time.perf_counter();summary['census']=census_analysis(out,c,quick);summary['seconds']['census']=time.perf_counter()-t
 summary['plots']=make_plots(out)
 summary['seconds']['total']=time.perf_counter()-start
 write_json(out/'summary.json',summary);report(out,c,summary,env);print('SUCCESS:',out,flush=True)
if __name__=='__main__':main()
