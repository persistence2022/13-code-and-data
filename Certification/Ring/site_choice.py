from pathlib import Path
import argparse
import csv
import time
import sys
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
sys.dont_write_bytecode=True
import numpy as np
import ordered as o

here=Path(__file__).resolve().parent

def fixed_grid():
    w=np.arange(33)*np.pi/16
    for a in (75,110,145):
        for h in range(12):
            phi=(h+.5)*np.pi/6
            q=1000*np.column_stack((120+42*np.sin(w+.13),a*np.cos(w+.19),a*(.75*np.sin(2*w+phi)+.15*np.cos(w-.31))))
            q[-1]=q[0]
            yield a,int(15+30*h),q

def minimum_loss(lo,hi):
    j=int(hi.argmax())
    lower=lo.copy()
    lower[j]=-np.inf
    k=int(lower.argmax())
    other=hi.copy()
    other[j]=0.
    v=other.max()
    risk=np.zeros(len(hi))
    if hi[j]>0:
        risk=np.maximum(0.,1-lo/hi[j])
    risk[j]=max(0.,1-lo[j]/v) if v>0 else 0.
    best=int(risk.argmin())
    assert np.isclose(min(risk[j],risk[k]),risk[best],rtol=0.,atol=1.e-14)
    assert risk[best]<=max(0.,1-lo.max()/hi[j])+1.e-14 if hi[j]>0 else risk[best]==0.
    return best,risk

def evaluate(Q,U0):
    selected=[]
    U=U0.copy()
    corrections=np.zeros_like(U)
    snapshots=[]
    stops={}
    for step in range(33):
        D,eta,S,variants=o.bounds(U,Q)
        L,H=variants['add_both']
        nominal=int(np.argmax(D))
        w,inc,riv=(v.item() for v in o.decisions((L,H),np.array([nominal])))
        best,risk=minimum_loss(L,H)
        assert abs(risk[nominal]-riv)<1.e-13
        j=nominal if riv<=.05 else best
        snapshots.append((L,H,nominal,w,inc,riv,best,risk[best]))
        if w<=.10:
            for key,site,bound in [('width',nominal,riv),('optional',j,risk[j]),('rival',nominal,riv),('inclusive',nominal,inc)]:
                if key not in stops and (key=='width' or bound<=.05):
                    stops[key]=(step,site,w,bound,nominal)
        if 'inclusive' in stops:
            break
        assert step<32
        score=eta[:-1].copy()
        wt=np.zeros(len(Q))
        for site in np.argsort(-H,kind='stable')[:4]:
            if H[site]<L.max():
                break
            for i,j,weight in o.cycles(S[site]):
                value=weight*5*(abs(S[site,i]-S[site,j])/o.sig)**4*o.beta[site]*(H[site]-L[site])/max(H[site],np.finfo(float).tiny)
                wt[i]+=value
                wt[j]+=value
        wt[0]+=wt[-1]
        wt=wt[:-1]
        wt=wt+.25*(np.roll(wt,1)+np.roll(wt,-1))
        if wt.max()>0:
            score*=1+8*wt/wt.max()
        score[selected]=-np.inf
        q=int(score.argmax())
        selected.append(q)
        corrections[q]=o.solve(Q[q:q+1])[0][0]-U0[q]
        ids=np.sort(selected)
        U=U0+np.column_stack([np.interp(np.arange(33),ids,vals,period=32) for vals in corrections[ids].T])
    assert len(stops)==4
    assert stops['width'][0]<=stops['optional'][0]<=stops['rival'][0]<=stops['inclusive'][0]
    return stops,selected,snapshots

def assess(name,A,phi,Q,U0):
    t=time.perf_counter()
    stops,order,snapshots=evaluate(Q,U0)
    elapsed=time.perf_counter()-t
    exact,its=o.solve(Q)
    ref=o.rain(o.C@exact.T+o.S0[:,None],np.zeros((len(o.C),33)))[0]
    masks=len(np.unique(exact[:-1]<o.g,axis=0))
    bolt=np.sort(ref.reshape(8,48).max(axis=1))
    gap=1-bolt[-2]/bolt[-1]
    assert ref.max()>0
    for L,H,j,w,inc,riv,best,rmin in snapshots:
        assert (L<=ref).all() and (ref<=H).all()
        assert 1-ref[j]/ref.max()<=riv+1.e-11
        assert 1-ref[best]/ref.max()<=rmin+1.e-11
    row=dict(path=name,amplitude_kN=A,phase_deg=phi,contact_sets=masks,other_bolt_gap=gap,
             peak=ref.max(),leader=int(ref.argmax())+1,most_iterations=int(its.max()),queries=' '.join(str(i+1) for i in order))
    for key in ('width','optional','rival','inclusive'):
        n,j,w,b,nom=stops[key]
        loss=1-ref[j]/ref.max()
        row.update({key+'_count':n,key+'_point':j+1,key+'_W':w,key+'_bound':b,key+'_loss':loss})
        if key=='optional':
            row['reassigned']=int(j!=nom)
        if key!='width':
            assert loss<=.05+1.e-11
    return row,elapsed

def tabulate(pop,crit,rows):
    out=dict(population=pop,stratum=crit,paths=len(rows),switching=sum(r['contact_sets']>1 for r in rows),
        near=sum(r['other_bolt_gap']<=.05 for r in rows),reassigned=sum(r['reassigned'] for r in rows))
    if not rows:
        return out
    for key in ('width','optional','rival','inclusive'):
        out[key+'_total']=sum(r[key+'_count'] for r in rows)
        out[key+'_delayed']=sum(r[key+'_count']>r['width_count'] for r in rows)
        out[key+'_over_limit']=sum(r[key+'_loss']>.05 for r in rows)
        out[key+'_maximum_loss']=max(r[key+'_loss'] for r in rows)
    return out

def write(path,rows):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--out',type=Path,default=here/'recomputed')
    args=cli.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    prior=[]
    results=[]
    loads=[]
    times=[]
    grid=list(fixed_grid())
    for a,phi,q in grid:
        for i,z in enumerate(q):
            loads.append(dict(amplitude_kN=a,phase_deg=phi,sample=i+1,axial_N=z[0],bending_x_N=z[1],bending_y_N=z[2]))
    old=[np.array(p['Q']) for group in o.groups for p in group['paths']]
    assert all(not np.allclose(q,x) for _,_,q in grid for x in old)
    assert len({x.tobytes() for _,_,x in grid})==36
    for k1,(name,Q,U0) in enumerate(o.study()):
        row,t=assess(name,'','',Q,U0)
        prior.append(row)
        times.append(dict(path=name,assessment_s=t))
        if (k1+1)%12:
            continue
        gi=k1//12
        group=o.groups[gi]
        T=np.array(group['training_Q'])
        Y,_=o.solve(T)
        for A,phi,q in grid:
            assert (q>=T.min(axis=0)).all() and (q<=T.max(axis=0)).all()
            assert len(np.unique(q[:-1],axis=0))==32
            assert not (q[:,None,:]==T[None,:,:]).all(2).any()
            pred=o.predict(q,T,Y,[.01,1,.01,.01,.01,1][gi])
            pid=f'N{gi+1}_A{A}_F{phi}'
            row,t=assess(pid,A,phi,q,pred)
            results.append(row)
            times.append(dict(path=pid,assessment_s=t))
    assert len(prior)==72 and len(results)==216
    with (here/'ordered_online.csv').open(encoding='utf-8-sig') as f:
        earlier={(r['path'],r['rule']):r for r in csv.DictReader(f) if r['method']=='add_both'}
    for row in prior:
        for key in ('rival','inclusive'):
            z=earlier[row['path'],key]
            assert row[key+'_count']==int(z['queries']) and row[key+'_point']==int(z['site'])
            assert row['queries'].split()[:int(z['queries'])]==z['order'].split()
    totals=[]
    for label,rows in [('principal',prior),('additional',results)]:
        totals.append(tabulate(label,'all',rows))
        for a in (75,110,145):
            if label=='additional':
                totals.append(tabulate(label,f'A{a}',[r for r in rows if r['amplitude_kN']==a]))
        for key,test in [('constant_set',lambda r:r['contact_sets']==1),('switching',lambda r:r['contact_sets']>1),('near',lambda r:r['other_bolt_gap']<=.05),('near_switching',lambda r:r['contact_sets']>1 and r['other_bolt_gap']<=.05)]:
            totals.append(tabulate(label,key,[r for r in rows if test(r)]))
    write(args.out/'phase_loads.csv',loads)
    write(args.out/'selection_paths.csv',prior+results)
    write(args.out/'selection_summary.csv',totals)
    write(args.out/'selection_times.csv',times)

if __name__=='__main__':
    main()
