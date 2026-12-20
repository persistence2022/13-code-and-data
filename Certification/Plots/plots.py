import csv
from pathlib import Path
import sys
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
folder=Path(__file__).resolve().parent
base=Path(sys.argv[2])/'Certification' if len(sys.argv)>2 else folder.parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else folder/'rendered'
out.mkdir(exist_ok=True,parents=True)
def read(f):
    with (base/f).open(encoding='utf-8-sig') as fp:return list(csv.DictReader(fp))
def save(f,n):
    f.savefig(out/(n+'.pdf'),metadata={'Creator':None,'Producer':None,'CreationDate':None})
    f.savefig(out/(n+'.png'),dpi=350)
    plt.close(f)
navy='#222222'
blue='#0072B2'
orange='#D55E00'
green='#009E73'
grey='#737373'
mpl.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','DejaVu Serif'],'mathtext.fontset':'stix','font.size':10,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#546376','axes.labelcolor':navy,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'xtick.labelsize':9,'ytick.labelsize':9,'pdf.fonttype':42,'legend.frameon':False,'legend.fontsize':9})
def axis(ax,label,gr='y'):
    ax.set_title(label[:3] if label.startswith('(') and ax.figure.get_figwidth()<7.4 else label,loc='left',pad=4,fontsize=10 if label.startswith('(') else 11)
    ax.grid(axis=gr,color='#DCE3E9',lw=.6)
    ax.set_axisbelow(True)
def keys(labels):return {x['method']:x for x in labels}
z=keys(read('Beam/two_coordinate.csv'))
f,(a,b)=plt.subplots(1,2,figsize=(7.1,2.75))
f.subplots_adjust(left=.09,right=.98,bottom=.22,top=.87,wspace=.34)
axis(a,'(a)   Competing stress ranges')
for j,(nm,vals,col,marker) in enumerate([('Site 1',[10]*3,blue,'o'),('Site 2',[10.01,9.945,9.88],orange,'s')]):
    a.plot(np.arange(3),vals,'-',marker=marker,c=col,label=nm,lw=1.25,ms=5)
a.set_xticks(range(3),['Predicted','Shifted','Exact'])
a.set_ylabel('Stress range (MPa)')
a.set_xlim(-.22,2.22);a.set_ylim(9.85,10.065);a.legend(loc='upper center',ncol=2)
axis(b,'(b)   Decision on the predicted history')
r=z['raw_uniform_trace']
vals=[float(r[k])*100 for k in ['width','loss','bound','rival_bound']]
b.bar(range(4),vals,color=[blue,orange,grey,green],width=.65)
for i,val in enumerate(vals):b.text(i,val+.36,f'{val:.2f}',ha='center',fontsize=9)
for i,t in enumerate([10,5,5,5]):b.hlines(t,i-.42,i+.42,colors='black',linestyles='--',linewidth=1.)
b.set_xticks(range(4),['Peak\nwidth','Actual\nloss','$R_{\\mathrm{cert}}$','$R_{\\mathrm{box}}$']);b.set_ylim(0,14.8);b.set_ylabel('Width or loss (%)')
save(f,'Figure_02')
rows=read('Ring/replay_by_path.csv')
go=[r for r in rows if r['policy']=='goal']
def total(name):
    return sum(int(r[name]) for r in go)
def step(ax):
    for name,nm,c,l in [('root','Global',grey,':'),('hybrid','Local',blue,'--'),('combined','Combined',green,'-')]:
        t=np.arange(33)
        ax.step(t,[sum(int(row[name])<=b for row in go) for b in t],where='post',c=c,lw=1.6,ls=l,label=nm)
    ax.set(xlim=(0,32),ylim=(0,74),xticks=[0,8,16,24,32],yticks=[0,18,36,54,72],xlabel='Query budget',ylabel='Histories reaching tolerance')
    ax.legend(loc='upper left',handlelength=1.7)
f,(a,b)=plt.subplots(1,2,figsize=(7.15,3.08),gridspec_kw={'width_ratios':[1.08,1]})
f.subplots_adjust(left=.09,right=.982,bottom=.18,top=.885,wspace=.51)
axis(a,'(a)   First acceptance');step(a)
axis(b,'(b)   Queries across 72 histories','x')
labels=['Global','Weighted','Local','Local + weights','Local + shift','Combined']
tots=[total(x) for x in ['root','variable','hybrid','variable_hybrid','shift_intersection','combined']]
b.barh(range(6),tots,color=[grey,grey,blue,blue,green,green],height=.57)
for k,t in enumerate(tots):b.text(t+35,k,f'{t:,}',va='center',fontsize=9)
b.set_yticks(range(6),labels);b.invert_yaxis();b.set(xlim=(0,2600),xticks=[0,1000,2000],xlabel='Equilibrium queries')
save(f,'Figure_05')
stops=read('Beam/beam_stops.csv')
f,(a,b)=plt.subplots(1,2,figsize=(7.2,3.08))
f.subplots_adjust(left=.09,right=.97,bottom=.18,top=.88,wspace=.32)
for ax,N,label in [(a,257,'(a)'),(b,1025,'(b)')]:
    axis(ax,label+f'   {N:,} samples per history')
    for name,nm,col,mark in [('raw_uniform','Global',grey,'^'),('raw_uniform_trace','Local',blue,'o'),('shifted_weighted_trace','Shifted, weighted, local',green,'s')]:
        subset=[x for x in stops if x['method']==name and int(x['samples'])==N]
        ax.plot([float(x['phase_deg']) for x in subset],[int(x['all_queries']) for x in subset],color=col,marker=mark,ls={grey:":",blue:"--",green:"-"}[col],label=nm,markersize=4,linewidth=1.)
    ax.set(xticks=[0,90,180,270,315],xlabel='Phase (degrees)',ylabel='Queries including anchors')
    ax.margins(y=.12)
    lo,hi=ax.get_ylim()
    ax.set_ylim(lo,hi+.46*(hi-lo))
    ax.legend(loc='upper left',borderpad=.1,handlelength=1.5,fontsize=8.6)
save(f,'Figure_10')
records=read('Temporal/fixed_paths.csv')
def profile(ax,predictor,ga=False):
    vals=[z for z in records if z['predictor']==predictor]
    assert len(vals)==288
    budget=np.arange(33)
    for key,nm,col,ls in [('baseline','Ordered',grey,':'),('translated_temporal','Time',blue,'--'),('secant_temporal','Time + secant',green,'-')]:
        stops=np.array([int(v[key]) for v in vals])
        ax.step(budget,[(stops<=k).sum() for k in budget],lw=1.6,color=col,ls=ls,where='post',label=nm)
    ax.set(xlim=(-.2,32.3),ylim=(0,300),xticks=[0,8,16,24,32],yticks=[0,72,144,216,288],xlabel='Equilibrium queries',ylabel='Accepted histories')
    if ga:ax.legend(loc='lower right',handlelength=1.5,fontsize=8.7)
f,(a,b)=plt.subplots(1,2,figsize=(7.18,2.89))
f.subplots_adjust(left=.095,right=.976,bottom=.187,top=.833,wspace=.32)
for ax,key,tag in [(a,'interpolated','(a)'),(b,'frozen','(b)')]:
    axis(ax,tag);profile(ax,key)
f.legend(*a.get_legend_handles_labels(),loc='upper center',ncol=3,bbox_to_anchor=(.52,1.015),columnspacing=2,handlelength=2)
save(f,'Figure_14')
f=plt.figure(figsize=(7.55,3.72))
f.text(.047,.916,'Can a selected site capture 95% of peak rainflow demand?',fontweight='bold',fontsize=14)
f.text(.047,.842,'Stress intervals at fixed sites     /     Finite blocks     /     Unilateral contact',color=grey,fontsize=10)
a=f.add_axes([.104,.225,.347,.466])
axis(a,'(a)   Ring histories at fixed order');profile(a,'interpolated')
a.legend(loc='upper left',handlelength=1.5,fontsize=8.6,borderpad=.1)
b=f.add_axes([.568,.225,.388,.466])
axis(b,'(b)   Eccentric crosshead','x')
d=read('Study/shifted_ramp.csv')[4]
v=[100*float(d[k]) for k in ['width','loss']]
b.barh([1,0],v,height=.46,color=[blue,orange])
for i,(t,x) in enumerate(zip([10,5],v)):
    y=1-i
    b.plot([t,t],[y-.29,y+.29],color=navy,lw=1.35,ls='--')
    b.text(.23,y,['Width','Loss'][i]+f'  {x:.2f}%',color='white',va='center',fontsize=9.1,fontweight='bold')
    b.text(t+.16,y+.27,f'{t}% limit',fontsize=8.3)
b.set(xlim=(0,13.7),ylim=(-.45,1.65),xticks=[0,5,10],yticks=[],xlabel='Width or loss (%)')
f.text(.045,.045,'7,741 to 3,153 queries across 288 histories',fontsize=10,color=green,fontweight='bold')
f.text(.546,.045,'Peak width passes. Site retention fails.',fontsize=10,color=orange,fontweight='bold')
save(f,'Graphical_Abstract')
