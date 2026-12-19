"""Publication-friendly figures generated only from this run's CSV data."""
import csv,collections
from pathlib import Path
def make_plots(out):
 try:
  import matplotlib
  matplotlib.use('Agg')
  import matplotlib.pyplot as plt
 except ImportError:
  return 'Matplotlib missing; CSVs still available'
 plt.rcParams.update({'font.size':9,'figure.dpi':150,'savefig.dpi':300,'axes.spines.top':False,'axes.spines.right':False})
 out=Path(out)
 def load(n):
  p=out/n
  return list(csv.DictReader(open(p,encoding='utf-8'))) if p.exists() else []
 def save(fig,name):
  fig.tight_layout();fig.savefig(out/(name+'.pdf'),bbox_inches='tight');fig.savefig(out/(name+'.png'),bbox_inches='tight');plt.close(fig)
 s=[x for x in load('per_basis_minima.csv') if x['n']=='8']
 if s:
  fig,ax=plt.subplots(figsize=(11,3.6));x=range(len(s));ax.bar(x,[int(r['Sigma_min']) for r in s],color='#4378a3',label='Certified minimum')
  ax.scatter(x,[int(r['c2_plus_cstar']) for r in s],color='#222222',marker='_',s=90,label='Lower bound for at most one identity')
  ax.set_xticks(list(x),[r['f_hex'][2:] for r in s],rotation=90);ax.set_ylabel('Coefficient XOR cost');ax.set_xlabel('Degree-eight irreducible polynomial (hex)');ax.legend(frameon=False);save(fig,'fig_bounds')
 s=load('census_circuits.csv')
 if s:
  pairs=collections.Counter((int(r['Xd']),int(r['paar_det'])) for r in s)
  xx,yy=zip(*pairs);fig,ax=plt.subplots(figsize=(5.2,4));ax.scatter(xx,yy,s=[8+4*(pairs[p]**.65) for p in pairs],alpha=.65,color='#315f88');ax.axvline(152,ls='--',color='gray');ax.axhline(108,ls='--',color='gray');ax.set_xlabel('Direct XOR count');ax.set_ylabel('Paar-style XOR count');save(fig,'fig_census')
 s=load('slp_runs.csv')
 if s:
  fig,ax=plt.subplots(figsize=(7,4.5))
  for name in sorted(set(r['matrix'] for r in s)):
   pts={(int(r['xors']),int(r['depth'])) for r in s if r['matrix']==name}
   front=[p for p in pts if not any(q!=p and q[0]<=p[0] and q[1]<=p[1] for q in pts)]
   ax.scatter([p[0] for p in front],[p[1] for p in front],label=name,s=32)
  ax.set_xlabel('Verified XOR instructions');ax.set_ylabel('Logic depth');ax.legend(frameon=False,ncol=2);save(fig,'fig_pareto')
 return 'generated'
