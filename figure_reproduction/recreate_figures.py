#!/usr/bin/env python3
"""Regenerate the census and six-panel SLP plots from verified experiment CSVs."""
import argparse, csv, collections, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def write(p, rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

def front(pts):
    return sorted(p for p in pts if not any(q!=p and q[0]<=p[0] and q[1]<=p[1] for q in pts))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    census=read(args.data/'census_circuits.csv'); runs=read(args.data/'slp_runs.csv')
    selected=read(args.data/'selected_matrices.csv')
    published=read(args.data/'published_slp.csv')
    assert len(census)==2540 and len(runs)==4002
    assert all(r['verified']=='True' for r in runs)
    assert len({tuple(r[k] for k in ('f_hex','u0','u1','u2','u3')) for r in census})==2540
    plt.rcParams.update({'font.family':'Liberation Serif','font.size':6.8,
                         'mathtext.fontset':'stix','axes.labelsize':7.5,
                         'axes.titlesize':7,'axes.edgecolor':'#52514e','axes.linewidth':.5,
                         'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.width':.5,
                         'ytick.major.width':.5,'xtick.color':'#52514e','ytick.color':'#52514e',
                         'axes.spines.top':False,'axes.spines.right':False,
                         'grid.color':'#e4e3df','grid.linewidth':.5,'axes.axisbelow':True,
                         'pdf.fonttype':42,'savefig.facecolor':'white','figure.facecolor':'white'})
    # Frequency cells: each unique coordinate corresponds to its exact multiplicity.
    counts=collections.Counter((int(r['Xd']),int(r['paar_det'])) for r in census)
    assert sum(counts.values())==2540
    x,y=zip(*counts)
    # The original blue-bubble style uses a square-root area scale and a log color scale.
    palette=[(1,(.382,.626,.919)),(2,(.302,.577,.908)),(3,(.240,.540,.900)),
             (4,(.212,.512,.875)),(5,(.198,.491,.846)),(6,(.187,.475,.825)),
             (8,(.167,.446,.786)),(10,(.151,.422,.754)),(16,(.120,.375,.691)),
             (24,(.098,.331,.620)),(36,(.082,.291,.553)),(48,(.071,.263,.506)),
             (64,(.060,.235,.459)),(81,(.051,.212,.420))]
    def color(n):
        return tuple(np.interp(np.log(n),np.log([a for a,b in palette]),[b[i] for a,b in palette]) for i in range(3))
    def size(n): return 4+46/9*math.sqrt(n)
    width,height=222.437,170.407
    fig=plt.figure(figsize=(width/72,height/72))
    ax=fig.add_axes([28.4869/width,(height-145.584)/height,192.51/width,144.144/height])
    ax.set_xlim(126,162);ax.set_ylim(97,136)
    ax.set_xticks(range(128,161,4));ax.set_yticks(range(100,136,5))
    ax.grid(True)
    ax.scatter(x,y,s=[size(counts[p]) for p in counts],
               c=[color(counts[p]) for p in counts],edgecolors='white',linewidths=.35,zorder=3)
    aes=next(r for r in selected if r['matrix']=='AES')
    aesx,aesy=int(aes['direct_xor']),int(aes['paar_det'])
    ax.axvline(aesx,c='#777777',ls='--',lw=.7,zorder=2)
    ax.axhline(aesy,c='#777777',ls='--',lw=.7,zorder=2)
    ax.text(152.4,99.6,rf'AES $X_d={aesx}$',fontsize=6,color='#55534f',rotation=90,ha='left',va='bottom')
    ax.text(126.55,aesy+.25,f'AES greedy = {aesy}',fontsize=6,color='#55534f',ha='left',va='bottom')
    vals={r['matrix']:(int(r['direct_xor']),int(r['paar_det'])) for r in selected}
    assert vals['LS16']==vals['YM-C4d']
    for name,label,xytext in [('LS16','LS16, YM-C4d',(129.4,121.2)),
                              ('YM-C4','YM-C4',(139.5,100.3)),
                              ('YM-C4s','YM-C4s',(157.2,98.8))]:
        ax.annotate(label,vals[name],xytext=xytext,fontsize=6,ha='left',va='bottom',
                    arrowprops=dict(arrowstyle='-',color='#595959',lw=.55,shrinkA=1.5,shrinkB=1.5))
    mx=max(counts.values())
    legend=[Line2D([],[],linestyle='',marker='o',markersize=math.sqrt(size(n))*1.15,
                   markerfacecolor=color(n),markeredgecolor='none',
                   label=f'{n} '+('matrix' if n==1 else 'matrices')) for n in [1,10,mx]]
    ax.legend(handles=legend,title='points per cell',title_fontsize=6.2,frameon=False,
              loc='upper left',borderaxespad=.28,handletextpad=.6,labelspacing=.25,handlelength=1.15)
    ax.set_xlabel(r'Direct XOR count $X_d$',labelpad=3)
    ax.set_ylabel('Deterministic greedy SLP XOR count',labelpad=3)
    for ext in ['pdf','png']:
        fig.savefig(args.out/f'fig_census.{ext}',dpi=500)
    plt.close(fig)
    write(args.out/'fig_census_cells.csv',[{'direct_xor':x,'deterministic_greedy_xor':y,'matrices':n} for (x,y),n in sorted(counts.items())])
    # Retain the 2x3 panel layout, typography, grid, four marker shapes/colors.
    # Published SLP values are a separate input, not newly generated runs.
    names=['AES','YM-C4','YM-C4d','LS16','YM-C4s','HAD-I']
    W,H=502.223,216.025
    fig=plt.figure(figsize=(W/72,H/72))
    plotrows=[]
    C={'paar':'#2a78d6','distance':'#eb6834','det':'#1baf7a','published':'#8a8984'}
    # Preserve ranges where useful; adapt only the numerical x scales to new points.
    xlim={'AES':(91.2,108.8),'YM-C4':(99,107),'YM-C4d':(115.5,118.5),
          'LS16':(110.5,121.5),'YM-C4s':(97,103),'HAD-I':(100.3,104.7)}
    for k,m in enumerate(names):
        ax=fig.add_axes([(25.08+161.4*(k%3))/W,(H-(94.838+96.739*(k//3)))/H,152.9/W,69.204/H])
        rr=[r for r in runs if r['matrix']==m]
        assert len(rr)==667
        def pts(s):return {(int(r['xors']),int(r['depth'])) for r in rr if s(r)}
        paar=front(pts(lambda r:r['style']=='paar'))
        distance=sorted(pts(lambda r:r['style']=='distance'))
        det=sorted(pts(lambda r:r['style']=='paar' and r['seed']==''))
        pub=[(int(r['xor']),int(r['depth'])) for r in published if r['matrix']==m]
        for cat,xy in [('Paar (Pareto)',paar),('Distance-guided',distance),('Paar (deterministic)',det),('Published SLP',pub)]:
            plotrows.extend({'matrix':m,'series':cat,'xor':a,'depth':b} for a,b in xy)
        def scatter(P,**kwargs):
            if P:ax.scatter(*zip(*P),**kwargs)
        # Draw coincident points at exactly the same coordinates, with nested sizes to show categories.
        for p in distance:
            both=p in paar or p in det
            scatter([p],s=32 if both else 17,marker='s',c=C['distance'],linewidths=0,zorder=3)
        for p in det:
            scatter([p],s=25 if p in paar else 16,marker='^',c=C['det'],linewidths=0,zorder=4)
        for p in paar:
            scatter([p],s=6 if p in det else (10 if p in distance else 17),marker='o',c=C['paar'],linewidths=0,zorder=5)
        scatter(pub,s=17,marker='D',facecolors='white',edgecolors=C['published'],linewidths=1,zorder=4)
        ax.set_title(m,loc='left',pad=4)
        ax.set_ylim(2,12.45);ax.set_yticks([2,4,6,8,10,12]);ax.set_xlim(*xlim[m])
        allpts=paar+distance+det+pub
        assert all(xlim[m][0]<=a<=xlim[m][1] for a,b in allpts)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
        ax.grid(True)
        if k%3==0:ax.set_ylabel('Logic depth',labelpad=3)
        else:ax.tick_params(labelleft=False)
        if k//3:ax.set_xlabel('Two-input XOR gates',labelpad=2)
    handles=[Line2D([],[],marker=mk,color='none',markerfacecolor=fc,markeredgecolor=ec,
                    markeredgewidth=lw,markersize=4.4,label=label) for mk,fc,ec,lw,label in
             [('o',C['paar'],C['paar'],0,'Paar (greedy)'),
              ('s',C['distance'],C['distance'],0,'Distance-guided'),
              ('^',C['det'],C['det'],0,'Paar (deterministic)'),
              ('D','white',C['published'],1,'published SLP')]]
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.53,1.001),frameon=False,
               ncols=4,columnspacing=1.5,handletextpad=.4,borderaxespad=.35)
    for ext in ['pdf','png']:
        fig.savefig(args.out/f'fig_pareto.{ext}',dpi=500)
    plt.close(fig)
    write(args.out/'fig_pareto_points.csv',plotrows)
    print(f'Census: {len(census)} rows; {len(counts)} coordinate cells; maximum cell multiplicity {mx}.')
    print(f'SLP: {len(runs)} verified run records; {len(plotrows)} plotted series/coordinate pairs.')
    print(f'Pearson r = {np.corrcoef([int(r["Xd"]) for r in census],[int(r["paar_det"]) for r in census])[0,1]:.6f}')
if __name__=='__main__':main()
