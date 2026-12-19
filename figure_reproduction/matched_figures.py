import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
ROOT=Path(__file__).resolve().parent
from recreate_figures import front
def read(p):
 with open(p,newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
def plot(data,out,direction):
 rr=read(data/'matched_slp_runs.csv');pub=read(ROOT/'published_slp.csv')
 plt.rcParams.update({'font.family':'Liberation Serif','font.size':8.3,'axes.titlesize':8.7,'axes.labelsize':9,'axes.edgecolor':'#52514e','axes.linewidth':.55,'xtick.color':'#52514e','ytick.color':'#52514e','axes.spines.top':False,'axes.spines.right':False,'grid.color':'#e4e3df','grid.linewidth':.5,'axes.axisbelow':True,'pdf.fonttype':42})
 names=['AES','YM-C4','YM-C4d','LS16','YM-C4s','HAD-I'];C={'paar':'#2a78d6','distance':'#eb6834','det':'#1baf7a','published':'#8a8984'}
 fig,axs=plt.subplots(2,3,figsize=(7.15,3.35),sharey=True)
 fig.subplots_adjust(left=.058,right=.985,bottom=.112,top=.857,wspace=.13,hspace=.40)
 plotrows=[]
 for k,(m,ax) in enumerate(zip(names,axs.flat)):
  rows=[x for x in rr if x['matrix']==m and x['direction']==direction];assert len(rows)==667
  def pts(fn):return {(int(r['xors']),int(r['depth'])) for r in rows if fn(r)}
  p=front(pts(lambda r:r['style']=='paar'))
  d=sorted(pts(lambda r:r['style']=='distance'))
  det=sorted(pts(lambda r:r['group']=='deterministic'))
  published=[(int(r['xor']),int(r['depth'])) for r in pub if r['matrix']==m] if direction=='forward' else []
  for title,lst in [('Paar front',p),('Distance-guided',d),('Paar deterministic',det),('Published SLP',published)]:
   plotrows+= [dict(matrix=m,direction=direction,series=title,xor=a,depth=b) for a,b in lst]
  def scatter(points,**kwargs):
   if points:ax.scatter(*zip(*points),**kwargs)
  for pt in d:scatter([pt],s=35 if pt in p or pt in det else 18,marker='s',c=C['distance'],linewidths=0,zorder=3)
  for pt in det:scatter([pt],s=29 if pt in p else 18,marker='^',c=C['det'],linewidths=0,zorder=4)
  for pt in p:scatter([pt],s=7 if pt in det else (11 if pt in d else 19),marker='o',c=C['paar'],linewidths=0,zorder=5)
  scatter(published,s=22,marker='D',facecolors='white',edgecolors=C['published'],linewidths=1,zorder=4)
  a=[x for x,y in p+d+det+published];l,h=min(a),max(a)
  if direction=='forward':
   # retain the established forward-panel ranges
   lim={'AES':(91.2,108.8),'YM-C4':(99,107),'YM-C4d':(115.5,118.5),'LS16':(110.5,121.5),'YM-C4s':(97,103),'HAD-I':(100.3,104.7)}
   ax.set_xlim(*lim[m])
  else:
   pad=max(1,(h-l)*.08);ax.set_xlim(l-pad,h+pad)
  ax.set_ylim(2,12.5);ax.set_yticks(range(2,13,2));ax.xaxis.set_major_locator(MaxNLocator(nbins=4,integer=True));ax.grid();ax.set_title(m,loc='left',pad=4)
  if k%3==0:ax.set_ylabel('Logic depth',labelpad=3)
  if k//3:ax.set_xlabel('Two-input XOR gates',labelpad=3)
 handles=[Line2D([],[],marker=mk,color='none',markerfacecolor=fc,markeredgecolor=ec,markeredgewidth=lw,markersize=5,label=lab) for mk,fc,ec,lw,lab in [('o',C['paar'],C['paar'],0,'Paar (greedy)'),('s',C['distance'],C['distance'],0,'Distance-guided'),('^',C['det'],C['det'],0,'Paar (deterministic)'),('D','white',C['published'],1,'Published SLP')]]
 if direction=='inverse':handles=handles[:3]
 fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.53,.995),frameon=False,ncol=len(handles),columnspacing=1.15,handletextpad=.35,fontsize=8.1)
 filename='fig_pareto' if direction=='forward' else 'fig_inverse_pareto'
 for ext in ['pdf','png']:fig.savefig(out/f'{filename}.{ext}',dpi=500)
 plt.close(fig)
 with open(out/f'{filename}_points.csv','w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(plotrows[0]));w.writeheader();w.writerows(plotrows)
if __name__=='__main__':
 data=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True)
 for d in ['forward','inverse']:plot(data,out,d)
