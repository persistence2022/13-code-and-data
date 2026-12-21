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
    ax.set_title(label[:3] if label.startswith('(') and ax.figure.get_figwidth()<7.4 else label,loc='left',pad=4,fontsize=11,fontweight='bold')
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
modes=[v for v in read('Grillage/mode_scan.csv') if v['shape']=='quadratic' and v['grid']=='main' and v['samples']=='129']
assert len(modes)==81
coeff=np.array([float(v['c']) for v in modes])
num=np.array([int(v['minimum']) for v in modes])
amb=np.array([int(v['base_unique'])==0 for v in modes])
assert all(int(v['time_unique']) for v in modes)
def placement(ax,ga=False):
    ax.plot(coeff,num,'o',c=blue,ms=3.2,label='Projection + time envelope')
    ax.scatter(coeff[amb],num[amb],edgecolor=orange,s=45,linewidths=1.15,facecolor='none',label='Two centres inconclusive',zorder=4)
    ax.set(xlim=(-.012,.415),ylim=(1.52,4.78 if ga else 4.64),xticks=[0,.1,.2,.3,.4],yticks=[2,3,4],xlabel='Load redistribution coefficient, $c$',ylabel='Minimum sensor count')
    ax.legend(loc='upper left',fontsize=8.4 if ga else 8.7,handlelength=1.0,borderpad=.2,handletextpad=.3,labelspacing=.35)
f=plt.figure(figsize=(7.18,5.11))
a=f.add_axes([.096,.614,.377,.329])
b=f.add_axes([.592,.614,.377,.329])
axis(a,'(a)')
axis(b,'(b)')
for col,ls,x,t in [(blue,'-','retention_a','0°'),(green,'--','retention_b','180°')]:
    a.plot(coeff,[100*float(v[x]) for v in modes],lw=1.55,c=col,ls=ls,label=t)
a.axhline(95,color=grey,lw=1.3,ls=':',label='95% target')
a.set(xlim=(-.012,.415),ylim=(0,106),xticks=[0,.1,.2,.3,.4],yticks=[0,25,50,75,100],xlabel='Load redistribution coefficient, $c$',ylabel='Peak retained by rods 2 and 6 (%)')
a.legend(loc='lower left',handlelength=1.55,borderpad=.35,fontsize=9)
placement(b)
g=f.add_axes([.096,.115,.525,.318])
axis(g,'(c)')
sites=[v for v in read('Grillage/placement_bounds.csv') if v['shape']=='quadratic' and v['grid']=='main' and v['samples']=='129' and v['rod']=='5' and v['angle_deg']=='180' and .294<float(v['c'])<.311]
sites.sort(key=lambda x:float(x['c']))
labels=[format(float(v['c']),'.3f') for v in sites]
assert labels==['0.295','0.300','0.305','0.310']
series=[('project','Projection','^',grey),('secant_project','Secant + projection','s',orange),('combined','Secant + projection + time','o',blue),('midpoint','Midpoint update','D',green),('cache','Direct retention','x',navy)]
for j,(k,name,m,col) in enumerate(series):
    g.plot(np.arange(4)+(j-2)*.117,[100*float(v[k+'_upper']) for v in sites],linestyle='none',marker=m,c=col,mew=1.2,ms=5.1,mfc='white' if j in (0,1) else col,label=name)
g.axhline(95,color=grey,lw=1.3,ls=':',label='95% target')
g.set(xlim=(-.48,3.48),xticks=range(4),xticklabels=labels,ylim=(93.35,97.85),yticks=[94,95,96,97],xlabel='Load redistribution coefficient, $c$',ylabel='Rod 5 retention (%)')
g.legend(loc='center left',bbox_to_anchor=(1.045,.49),fontsize=9.2,handlelength=1.1,borderpad=0,handletextpad=.6,labelspacing=.53)
save(f,'Figure_16')
f=plt.figure(figsize=(7.7,3.68))
f.text(.048,.905,'How many sensors capture at least 95% of peak rainflow demand?',fontweight='bold',fontsize=13.5)
f.text(.048,.825,'Stress intervals from contact residuals bound the demand at each candidate site.',color=grey,fontsize=10)
a=f.add_axes([.085,.23,.355,.456])
axis(a,'(a)   Missed maxima at power five','x')
r=next(v for v in read('Intervals/endpoint_summary.csv') if v['n']=='all')
n=int(r['boxes'])
temporal=read('Intervals/endpoint_candidates.csv')
miss=sum(float(v['temporal'])+5.e-9<float(v['maximum']) for v in temporal)
bars=[int(r['best_two_below']),int(r['best_three_below']),miss]
a.set(xlim=(0,620),ylim=(-.5,2.6),yticks=[],xticks=[0,200,400,600],xlabel='Interval boxes out of '+str(n))
a.barh([2,1,0],bars,height=.53,color=[grey,grey,blue])
for i,(s,value) in enumerate(zip(['Two signals','Three signals','Time envelope'],bars)):
    a.text(10,2-i,s,color='white' if value else blue,va='center',fontsize=9.3,fontweight='bold')
    a.text(value+14 if value else 230,2-i,str(value),color=navy,va='center',fontsize=10,fontweight='bold')
b=f.add_axes([.551,.23,.414,.456])
axis(b,'(b)   Grillage at fixed resultant and moments')
placement(b,True)
f.text(.05,.045,'The envelope bounds all 960 maxima.',fontsize=10,color=navy,fontweight='bold')
f.text(.535,.045,'One minimum set at each of 81 settings.',fontsize=10,color=navy,fontweight='bold')
save(f,'Graphical_Abstract')

