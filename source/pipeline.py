"""One-click setup verification, execution, strict audit, paper export, and evidence archive."""
from pathlib import Path
import argparse,csv,datetime as dt,hashlib,json,os,platform,re,shutil,subprocess,sys,tempfile,time,zipfile
from collections import Counter
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'src'))
import numpy as np
import matplotlib
import psutil
from field import GF,matrix,binary_rows,parse
from circuits import verify
def now():return dt.datetime.now().astimezone().isoformat()
def load(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def store(p,d):Path(p).write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
def table(p):return list(csv.DictReader(open(p,encoding='utf-8',newline='')))
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def capture(cmd,timeout=30):
 try:
  p=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=timeout)
  return {'returncode':p.returncode,'stdout':p.stdout.strip(),'stderr':p.stderr.strip()}
 except Exception as e:return {'returncode':None,'stdout':'','stderr':str(e)}
def ps_json(script):
 r=capture(['powershell.exe','-NoProfile','-Command',script],30)
 try:return json.loads(r['stdout'].lstrip('\ufeff'))
 except Exception:return {'unavailable':True,'detail':r['stderr'][:500]}
def collect_hardware():
 meta={'os':platform.platform(),'os_name':platform.system(),'os_release':platform.release(),'os_version':platform.version(),'architecture':platform.machine(),'python_executable':sys.executable,'python_version':platform.python_version(),'python_build':platform.python_build(),'python_implementation':platform.python_implementation(),'python_prefix':sys.prefix,'python_base_prefix':sys.base_prefix,'isolated_venv':sys.prefix!=sys.base_prefix,'numpy':np.__version__,'matplotlib':matplotlib.__version__,'psutil':psutil.__version__,'physical_cores':psutil.cpu_count(logical=False),'logical_processors':psutil.cpu_count(logical=True),'ram_bytes':psutil.virtual_memory().total,'ram_gib':round(psutil.virtual_memory().total/1024**3,3),'cpu_model':platform.processor(),'gpu':'not detected'}
 try:
  f=psutil.cpu_freq()
  meta['clock_MHz_observed']={'current':f.current,'min':f.min,'max':f.max} if f else None
 except Exception:meta['clock_MHz_observed']=None
 if os.name=='nt':
  data=ps_json("[Console]::OutputEncoding=[System.Text.Encoding]::UTF8; Get-CimInstance Win32_Processor | Select-Object Name,Manufacturer,NumberOfCores,NumberOfLogicalProcessors,MaxClockSpeed,CurrentClockSpeed,L2CacheSize,L3CacheSize | ConvertTo-Json -Compress")
  meta['windows_cpu']=data
  p=data[0] if isinstance(data,list) and data else data
  if isinstance(p,dict):
   meta['cpu_model']=p.get('Name',meta['cpu_model']);meta['nominal_max_clock_MHz']=p.get('MaxClockSpeed')
  meta['windows_os']=ps_json("[Console]::OutputEncoding=[System.Text.Encoding]::UTF8; Get-CimInstance Win32_OperatingSystem | Select-Object Caption,Version,BuildNumber,OSArchitecture | ConvertTo-Json -Compress")
  meta['gpu']=ps_json("[Console]::OutputEncoding=[System.Text.Encoding]::UTF8; Get-CimInstance Win32_VideoController | Select-Object Name,DriverVersion,AdapterRAM | ConvertTo-Json -Compress")
 else:
  s=capture(['lscpu'])['stdout'];meta['lscpu']=s
  m=re.search(r'^Model name:\s*(.*)$',s,re.M)
  if m:meta['cpu_model']=m.group(1)
  if meta.get('clock_MHz_observed'):meta['nominal_max_clock_MHz']=meta['clock_MHz_observed']['max']
 nv=capture(['nvidia-smi','--query-gpu=name,memory.total,driver_version','--format=csv,noheader'])
 if nv['returncode']==0:meta['nvidia_gpu']=nv['stdout']
 # Nominal reported frequency is not a measured fixed runtime clock.
 return meta
def compiler_path(given,c):
 chosen=given or os.environ.get('CIRCMDS_COMPILER') or c.get('compiler','g++')
 p=shutil.which(str(chosen)) or (str(Path(chosen).resolve()) if Path(chosen).is_file() else None)
 if not p:raise RuntimeError(f'Compiler not located: {chosen}. Run INSTALL_WINDOWS.bat.')
 p=str(Path(p).resolve())
 os.environ['PATH']=str(Path(p).parent)+os.pathsep+os.environ.get('PATH','')
 return p
def preflight(c,compiler):
 # No user-site or ambient PYTHONPATH should be needed.
 if os.environ.get('CIRCMDS_REQUIRE_VENV')=='1' and sys.prefix==sys.base_prefix:raise RuntimeError('Isolation check failed: not running inside the project virtual environment')
 for m in ('numpy','matplotlib','psutil'):
  mod=__import__(m)
  if sys.prefix!=sys.base_prefix:
   try:Path(mod.__file__).resolve().relative_to(Path(sys.prefix).resolve())
   except ValueError:raise RuntimeError(f'{m} came from outside private venv: {mod.__file__}')
 flags=c['compiler_flags'];t=time.perf_counter()
 with tempfile.TemporaryDirectory(prefix='circmds_preflight_') as folder:
  root=Path(folder);src=root/'probe.cpp';exe=root/('probe.exe' if os.name=='nt' else 'probe')
  src.write_text('#include <iostream>\n#include <filesystem>\nint main(){std::cout << "CIRCMDS_CPP17_OK";return 0;}\n')
  cmd=[compiler,*flags,str(src),'-o',str(exe)]
  r=capture(cmd,120)
  if r['returncode']!=0:raise RuntimeError('C++17 compile probe failed: '+str(r))
  r2=capture([exe],30)
  if r2['returncode']!=0 or r2['stdout']!='CIRCMDS_CPP17_OK':raise RuntimeError('C++17 executable cannot run: '+str(r2))
 p=capture([sys.executable,'-I','-m','pip','check'],120)
 if p['returncode']!=0:raise RuntimeError('pip check failed: '+str(p))
 f=capture([sys.executable,'-I','-m','pip','freeze','--all'],60)
 if f['returncode']!=0:raise RuntimeError('Cannot record installed package versions: '+str(f))
 info={'timestamp':now(),'status':'PASS','elapsed_seconds':time.perf_counter()-t,'hardware':collect_hardware(),'compiler':{'path':compiler,'flags':flags,'version':capture([compiler,'--version'])['stdout'],'target':capture([compiler,'-dumpmachine'])['stdout'],'fullversion':capture([compiler,'-dumpfullversion'])['stdout']},'pip_check':p['stdout'],'pip_freeze':f['stdout']}
 print('PREFLIGHT PASS | Python:',sys.executable,'| C++:',compiler,flush=True)
 return info
def default_mat_key(c):
 return [(x['name'],parse(x['polynomial']),tuple(map(parse,x['row'])),x.get('kind','circulant')) for x in c['matrices']]
def baseline_config(c):
 d=load(ROOT/'reference/default_experiment_config.json')
 keys=['degree_min','degree_max','census_cutoff','selected_paar_restarts','depth_study_caps','depth_study_restarts_per_cap','distance_guided_restarts','census_paar_restarts','aes_like_roundtrips','run_independent_census_minor_check','run_census_circuits','run_rd','run_aes_like']
 return all(c[k]==d[k] for k in keys) and default_mat_key(c)==default_mat_key(d)
def audit(out,c,mode):
 s=load(out/'summary.json'); checks=[]
 def check(label,actual,expected=None,cond=None):
  ok=bool(cond if cond is not None else actual==expected)
  checks.append({'check':label,'actual':actual,'expected':expected,'pass':ok})
 def required(filename):check('exists '+filename,filename,cond=(out/filename).is_file() and (out/filename).stat().st_size>0)
 for f in ['summary.json','environment.json','config_used.json','per_basis_minima.csv','degree_summary.csv','validation.csv','criterion8.csv','census8.csv','symbolic_69_minors.csv','report.md','methods_en.txt','paper_tables.tex','Q_linear_factor_certificate.csv','fig_bounds.pdf','fig_bounds.png','preflight.json','pip_freeze.txt']:required(f)
 base=mode=='full' and baseline_config(c)
 q=table(out/'Q_linear_factor_certificate.csv');check('all four cubic polynomials lack affine-linear factors',sum(r['has_linear_factor']=='True' for r in q),0)
 check('symbolic minor count',s['symbolic']['minors'],69);check('symbolic distinct minors',s['symbolic']['distinct'],16)
 check('criterion decisions',s['validation']['criterion_pairs'],1966080)
 check('criterion disagreements',s['validation']['criterion_disagreements'],0)
 check('lower bound violations',s['validation']['all']['violations'],0)
 check('survey compared field mismatches',s['survey']['reference_mismatched_fields'],0)
 check('all survey witnesses certified',s['survey']['certified'],s['survey']['total'])
 if base:
  for k,v in {'total':8795,'certified':8795,'c2_equal':8794,'trinomials':31,'reference_mismatched_fields':0}.items():check('degree survey: '+k,s['survey'][k],v)
  for k,v in {'checked':5699185,'mds':3534140,'violations':0,'tight_k0':264,'tight_k1':320,'tight_k2':172}.items():check('all validation: '+k,s['validation']['all'][k],v)
  for k,v in {'checked':6184,'mds':2540,'minimizers':92}.items():check('degree-eight census: '+k,s['validation']['degree8'][k],v)
 if mode!='algebra':
  for f in ['selected_matrices.csv','slp_runs.csv','rd4.json','fig_pareto.pdf','fig_pareto.png']:required(f)
  if c['run_rd']:required('related_differentials.csv')
  if c['run_census_circuits']:
   for f in ['census_circuits.csv','census_article_statistics.json','fig_census.pdf','fig_census.png']:required(f)
  sel=table(out/'selected_matrices.csv');check('selected matrix count',len(sel),len(c['matrices']))
  check('all selected branch numbers five',sum(int(r['branch_d'])==5 and int(r['branch_l'])==5 for r in sel),len(sel))
  runs=table(out/'slp_runs.csv');check('all selected run verification flags',sum(r['verified']=='True' for r in runs),len(runs))
  check('roundtrip passed/requested',sum(int(r['roundtrips_passed']) for r in sel),sum(int(r['roundtrips_requested']) for r in sel))
  srd=s['selected'];check('AES FIPS-197 known-answer test',srd['aes_kat'],'69c4e0d86a7b0430d8cdb78070b4c55a')
  check('GF(16) exact RD pairs',srd['rd4_pairs'],720);check('four-round truncated active S-box bound',srd['truncated_active_sboxes'][3],25)
  if mode=='full':check('GF(16) independent C cross-check',s.get('rd4_bruteforce'),'brute force pairs = 720')
  if base:
   check('selected rounds total',sum(int(r['roundtrips_passed']) for r in sel),60000)
   check('independent census minor checks',s['census']['independent_minor_checks'],2540)
   check('census SLP rows',s['census']['slp_census_rows'],2540)
   check('selected heuristic runs (excluding external files)',srd['slp_runs']-srd['external_circuits'],4002)
   rd=table(out/'related_differentials.csv')
   check('all six RD pairs',[int(r['pairs']) for r in rd],[9180,6120,6120,6120,9180,3060])
   check('all six RD triples',[int(r['triples']) for r in rd],[3060,2040,2040,2040,3060,1020])
  # Re-verify saved SLPs independently of their previously recorded flags.
  for item in c['matrices']:
   ident=re.sub(r'[^A-Za-z0-9_]','_',item['name']);g=GF(parse(item['polynomial']));M=matrix(list(map(parse,item['row'])),item.get('kind','circulant'))
   for label in ('direct','paar','best','inverse_paar'):
    path=out/'slp'/f'{ident}_{label}.json';required(str(path.relative_to(out)))
    if path.exists():
     z=load(path);actual=verify(binary_rows(g,g.invert(M) if label=='inverse_paar' else M),4*g.n,z['gates'],z['outputs'])
     check(f'SLP {ident}/{label} exact XOR/depth',[actual['xors'],actual['depth']],[z['xors'],z['depth']])
 passed=all(x['pass'] for x in checks)
 return {'timestamp':now(),'mode':mode,'baseline_configuration':base,'status':'PASS' if passed else 'FAIL','article_exact_baseline_complete':base and passed,'original_BP_and_Xiang_reproduced':False,'limitations':['Original Boyar–Peralta and Xiang implementations/runs were not supplied. New distance-guided upper bounds must not be relabelled as original results.','Exact algebra, RD and all included heuristic/functional tests are newly generated.','No physical hardware area/power measurements; nominal clock is not a fixed runtime measurement.'],'checks':checks}
def flatten(prefix,obj,rs):
 if isinstance(obj,dict):
  for k,v in obj.items():flatten(f'{prefix}.{k}' if prefix else k,v,rs)
 else:rs.append((prefix,json.dumps(obj,ensure_ascii=False) if isinstance(obj,(list,dict)) else str(obj)))
def article_parameters(out,c,pre,aud):
 summ=load(out/'summary.json');env=load(out/'environment.json');records=[]
 for prefix,value in [('project',c),('hardware',pre['hardware']),('compiler',pre['compiler']),('summary',summ),('verification',{'status':aud['status'],'article_exact_baseline_complete':aud['article_exact_baseline_complete'],'original_BP_and_Xiang_reproduced':False})]:flatten(prefix,value,records)
 with open(out/'article_parameters.csv','w',newline='',encoding='utf-8-sig') as f:
  w=csv.writer(f);w.writerow(['Parameter','Actual value']);w.writerows(records)
 h=pre['hardware'];p=pre['compiler']
 text=f'''# Actual experiment parameters for the manuscript

Run status: **{aud['status']}**  
Manuscript baseline complete (exact experiments and newly implemented heuristics): **{aud['article_exact_baseline_complete']}**  
Original Boyar–Peralta and Xiang executions reproduced: **NO**  
Project: {c.get('project','')}  
Researcher: {c.get('researcher','')}  
Institution: {c.get('institution','')}  

## Hardware and software
- CPU: {h.get('cpu_model','not detected')}
- Physical cores: {h.get('physical_cores')}; logical processors: {h.get('logical_processors')}
- Reported nominal maximum clock: {h.get('nominal_max_clock_MHz','not detected')} MHz (not a fixed measured runtime frequency)
- RAM: {h.get('ram_gib')} GiB
- OS: {h.get('os')}
- Architecture: {h.get('architecture')}
- GPU: {h.get('nvidia_gpu',h.get('gpu'))}
- Python: {h.get('python_version')}; isolated virtual environment: {h.get('isolated_venv')}
- NumPy: {h.get('numpy')}; Matplotlib: {h.get('matplotlib')}; psutil: {h.get('psutil')}
- C++ compiler: {p.get('version','').splitlines()[0] if p.get('version') else p.get('path')}
- C++ target: {p.get('target')}
- Exact compilation flags: {' '.join(p['flags'])}
- Python package versions: pip_freeze.txt.

## Experimental parameters
- Degree range: {c['degree_min']}–{c['degree_max']}; census cutoff: {c['census_cutoff']}
- Seed (functional tests): {c['seed']}; selected Paar random restarts: {c['selected_paar_restarts']}
- Depth caps: {c['depth_study_caps']}; repetitions per cap: {c['depth_study_restarts_per_cap']}
- Distance-guided restarts: {c['distance_guided_restarts']}; census Paar restarts: {c['census_paar_restarts']}
- AES-like round-trip tests per eight-bit matrix: {c['aes_like_roundtrips']}
- Exact RD patterns: 6561; all three coordinate conditions at input and output.
- For measured stage durations see timing_by_stage.csv. No device throughput, ASIC area or power is inferred.

## Paper material
Use methods_en.txt for a description of the new run, paper_tables.tex for actual tables, article_parameters.csv for all settings, and the figure files for the results. See verification_report.json for each audit check.

The original BP/Xiang tools and historical results are outside the scope of this automatic run. Report the actual reimplemented optimizers; use source-backed external executions and verified SLP artifacts if the original comparison is retained.
'''
 (out/'ARTICLE_READY.md').write_text(text,encoding='utf-8')
 with open(out/'timing_by_stage.csv','w',newline='',encoding='utf-8') as f:
  w=csv.writer(f);w.writerow(['stage','elapsed_seconds']);w.writerows(summ['seconds'].items())
def evidence_zip(out):
 # Never include installed libraries, executable binaries, or unrelated files.
 source_files=[p for p in ROOT.glob('*') if p.is_file() and p.suffix in ('.py','.ps1','.sh','.bat','.json','.txt','.md')]
 for folder in ('src','reference','external_slp'):
  source_files.extend(p for p in (ROOT/folder).rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix.lower() not in ('.pyc','.exe','.dll','.zip'))
 run_files=[p for p in out.rglob('*') if p.is_file() and p.name not in ('core','bf','core.exe','bf.exe','Supplementary_Article_Results.zip','manifest_sha256.txt') and p.suffix.lower() not in ('.exe','.dll','.pyc','.zip')]
 entries=[(p,'source/'+p.relative_to(ROOT).as_posix()) for p in sorted(source_files)]+[(p,'results/'+p.relative_to(out).as_posix()) for p in sorted(run_files)]
 manifest='\n'.join(f'{sha(p)}  {name}' for p,name in entries)+'\n'
 (out/'manifest_sha256.txt').write_text(manifest,encoding='utf-8')
 target=out/'Supplementary_Article_Results.zip'
 with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
  for p,name in entries:z.write(p,name)
  z.writestr('manifest_sha256.txt',manifest)
 with zipfile.ZipFile(target) as z:
  if z.testzip() is not None:raise RuntimeError('Evidence ZIP failed integrity test')
 return target
def run_checked(args,log):
 print('START:', ' '.join(map(str,args)),flush=True)
 with subprocess.Popen(list(map(str,args)),cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf-8',errors='replace',bufsize=1) as p:
  for line in p.stdout:
   print(line,end='',flush=True);log.write(line);log.flush()
  if p.wait()!=0:raise RuntimeError(f'subprocess exit {p.returncode}: {args[1]}')
def main():
 a=argparse.ArgumentParser();a.add_argument('--mode',choices=['quick','full','algebra'],default='full');a.add_argument('--config',default=str(ROOT/'config.json'));a.add_argument('--compiler');a.add_argument('--output');a.add_argument('--preflight',action='store_true');o=a.parse_args()
 c=load(o.config);cc=compiler_path(o.compiler,c);c['compiler']=cc
 pre=preflight(c,cc)
 if o.preflight:
  p=ROOT/'logs';p.mkdir(exist_ok=True);store(p/'preflight_latest.json',pre);return
 run_id=dt.datetime.now().strftime('%Y%m%d_%H%M%S_%f');out=Path(o.output).resolve() if o.output else ROOT/'results'/f'{o.mode}_{run_id}'
 if out.exists():raise RuntimeError('Output directory exists; refusing to overwrite')
 logs=ROOT/'logs';logs.mkdir(exist_ok=True);runtime=logs/f'config_{run_id}.json';store(runtime,c);logfile=logs/f'run_{run_id}.log';start=time.perf_counter()
 try:
  with open(logfile,'w',encoding='utf-8') as log:
   run_checked([sys.executable,'-u',ROOT/'run.py','--mode',o.mode,'--config',runtime,'--output',out],log)
   store(out/'preflight.json',pre);(out/'pip_freeze.txt').write_text(pre['pip_freeze']+'\n',encoding='utf-8')
   # Augment metadata with a structured, actual hardware report and exact compiler path.
   env=load(out/'environment.json');env['actual_hardware_structured']=pre['hardware'];env['resolved_compiler']=pre['compiler'];env['isolated_venv']=pre['hardware']['isolated_venv'];env['pipeline_source_sha256']=sha(ROOT/'pipeline.py');store(out/'environment.json',env)
   run_checked([sys.executable,'-u',ROOT/'paper_export.py',out],log)
   audit_result=audit(out,c,o.mode);store(out/'verification_report.json',audit_result)
   article_parameters(out,c,pre,audit_result)
   if audit_result['status']!='PASS':raise RuntimeError('Audit failed: inspect verification_report.json')
   if not audit_result['article_exact_baseline_complete']:
    (out/'CUSTOM_OR_QUICK_RUN.txt').write_text('This run passed its checks but is not the complete original manuscript baseline. Use default full settings for that purpose.\n')
   log.write('AUDIT PASSED\n');log.flush()
  shutil.copy2(logfile,out/'execution.log')
  setup_log=os.environ.get('CIRCMDS_SETUP_LOG')
  # The transcript may still be open on Windows; it remains in logs/ rather than copying an incomplete transcript.
  if setup_log:(out/'setup_log_location.txt').write_text(str(setup_log)+'\n')
  marker={'status':'COMPLETED','verification':'PASS','baseline_exact_complete':audit_result['article_exact_baseline_complete'],'original_BP_Xiang_reproduced':False,'pipeline_elapsed_seconds':time.perf_counter()-start,'completed':now()}
  store(out/'COMPLETED.json',marker)
  target=evidence_zip(out)
  print('\nARTICLE PIPELINE COMPLETED:',out,flush=True);print('Audit:',audit_result['status'],'| baseline:',audit_result['article_exact_baseline_complete'],flush=True);print('Supplementary ZIP:',target,flush=True)
 except Exception as exc:
  if out.exists():
   if (out/'COMPLETED.json').exists():(out/'COMPLETED.json').unlink()
   (out/'FAILED.txt').write_text(str(exc)+'\n',encoding='utf-8')
  print('PIPELINE FAILED:',exc,flush=True);raise
if __name__=='__main__':main()
