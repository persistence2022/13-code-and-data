from pathlib import Path
from collections import defaultdict
import csv
import math
import argparse
import crosshead as c

st=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('--out',type=Path,default=st/'recomputed')
folder=parser.parse_args().out
folder.mkdir(exist_ok=True,parents=True)

def read(fn):return list(csv.DictReader((st/fn).open('r',encoding='utf-8-sig')))
C=read('crosshead_cases.csv')
out=defaultdict(list)
def one(x,r,m):
    d,l,h,res=c.interval(x,r,m)
    pairs,_=c.ranges(x,r)
    rad=(2**(m-1)*(.5*r[0]**m+.5*r[-1]**m+sum(v**m for v in r[1:-1])))**(1/m)/c.sigma
    lw,hw=max(d**(1/m)-rad,0.)**m,(d**(1/m)+rad)**m
    ranges=[abs(x[i]-x[j]) for i,j,w in pairs for _ in range(round(2*w))]
    ranges.extend([0.]*(len(x)-1-len(ranges)))
    margin=2*max(r)
    lo=.5*sum((max(0.,z-margin)/c.sigma)**m for z in ranges)
    hi=.5*sum(((z+margin)/c.sigma)**m for z in ranges)
    return d,(l,h),(max(l,lw),min(h,hw)),(max(l,lw,lo),min(h,hw,hi))
def intervals(f,e,a,m,corrected,ex):
    q=[ex[t] if t in corrected else (c.translation(t),)*2 for t in f]
    p=[0 if t in corrected else t*e/100 for t in f]
    ans=[]
    for b in [0,.5,1.]:
        preds=[(z[0]-b*v/15000,z[1]+b*v/15000) for z,v in zip(q,p)]
        if b<1:
            er=[(1-b)*abs(v)*math.sqrt(2/15000) for v in p]
        else:
            rs=[c.residual(z,t,e) for z,t in zip(preds,f)]
            er=[math.sqrt((r+s)**2/20000+(r-s)**2/30000) for r,s in rs]
        tmp=[]
        for i,area in enumerate([a,100.]):
            x=[c.stress(z,i,area) for z in preds]
            beta=(10000/area)/math.sqrt(12000)
            r=[beta*z+c.guard for z in er]
            tmp.append(one(x,r,m))
        ans.append(tmp)
    return ans
def decide(d,pairs,truth):
    l,h=list(zip(*pairs))
    assert all(z<=y<=v for z,v,y in zip(l,h,truth))
    j=int(d[1]>d[0])
    w=2*(max(h)-max(l))/(max(h)+max(l))
    rival=max(0,1-l[j]/h[1-j])
    inc=1-l[j]/max(h)
    loss=1-truth[j]/max(truth)
    assert loss<=rival+1e-10
    return dict(choice=j+1,width=w,rival=rival,inclusive=inc,loss=loss)
def examine(row):
    hist=row['history']
    f=c.histories[hist]
    e=float(row['eccentricity_mm'])
    a=float(row['left_area_mm2'])
    m=int(row['exponent'])
    truth=[float(row[k]) for k in ('reference_left','reference_right')]
    ex={t:c.reference(t,e) for t in f}
    order=list(map(int,row['load_order_N'].split()))
    z=defaultdict(dict)
    for k in range(len(order)+1):
        ans=intervals(f,e,a,m,order[:k],ex)
        for b in ['original','shift','both','fullstep']:
            ids={'original':[0],'shift':[1],'both':[0,1],'fullstep':[2]}[b]
            for v,idx in [('uniform',1),('weighted',2),('ordered',3)]:
                pairs=[(max(ans[q][j][idx][0] for q in ids),min(ans[q][j][idx][1] for q in ids)) for j in [0,1]]
                for m0 in dict.fromkeys([0,ids[-1]]):
                    name=b+'-'+v+'-'+['orig','shift','full'][m0]
                    dd=[ans[m0][j][0] for j in (0,1)]
                    q=decide(dd,pairs,truth)
                    for mode,ok in dict(width=q['width']<=.1,minimum1=q['width']<=.1 and (e==0 or k>=1),rival=q['width']<=.1 and q['rival']<=.05,inclusive=q['width']<=.1 and q['inclusive']<=.05,justmax=(e==0 or k==1),initial=k==0).items():
                        if mode not in z[name] and ok:z[name][mode]=dict(hist=hist,e=e,a=a,m=m,k=k,**q)
    for mode in ['width','rival','inclusive']:
        mine=z['original-uniform-orig'][mode]
        assert mine['k']==int(row[mode+'_queries']) and mine['choice']==int(row[mode+'_site'])
    for name,tests in z.items():
        for mode,q in tests.items():
            out[name,mode].append(q)
for row in C:examine(row)
with (folder/'controls.csv').open('w',newline='') as fd:
    keys=['name','mode','n','queries','initial_accept','over5','max_loss','widthfail','rivalfail','max_width','wrong','mean_loss']
    writer=csv.DictWriter(fd,fieldnames=keys)
    writer.writeheader()
    for (name,mode),r in out.items():
        row=dict(name=name,mode=mode,n=len(r),queries=sum(x['k'] for x in r),initial_accept=sum(x['k']==0 for x in r),over5=sum(x['loss']>.05 for x in r),max_loss=max(x['loss'] for x in r),widthfail=sum(x['width']>.1 for x in r),rivalfail=sum(x['rival']>.05 for x in r),max_width=max(x['width'] for x in r),wrong=sum(x['loss']>1e-9 for x in r),mean_loss=sum(x['loss'] for x in r)/len(r))
        writer.writerow(row)

records=[]
for area in [98.7,98.8,98.9]:
    for ecc in [1.5,1.6,1.7]:
        row,_=c.evaluate('Ramp',ecc,area,5)
        examine(row)
        q=out['both-ordered-shift','width'][-1]
        r=out['both-ordered-shift','rival'][-1]
        lam=11*ecc/1500
        records.append(dict(area_mm2=area,offset_mm=ecc,
             lower_area_mm2=100*(1-lam)/(1+lam)/(.95**.2),
             upper_area_mm2=100*(1-lam/2)/(1+lam/2),
             width_budget=q['k'],width_choice=q['choice'],width=q['width'],
             loss=q['loss'],loss_bound=q['rival'],joint_budget=r['k'],
             joint_choice=r['choice'],joint_loss_bound=r['rival']))
with (folder/'shifted_ramp.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)
