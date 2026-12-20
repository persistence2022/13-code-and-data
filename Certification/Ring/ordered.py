from pathlib import Path
import os
import argparse
import csv
import json
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np

here=Path(__file__).resolve().parent
cli=argparse.ArgumentParser()
cli.add_argument('root',nargs='?',type=Path,default=here.parents[1])
cli.add_argument('--out',type=Path,default=here/'recomputed')
args=cli.parse_args() if __name__=='__main__' else cli.parse_args([])
if __name__=='__main__':
    args.out.mkdir(exist_ok=True,parents=True)
src=args.root/'Code_and_Data'
def jread(name):
    return json.loads((src/name).read_text(encoding='utf-8-sig'))
def write(name,rows):
    with (args.out/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
groups=jread('model_data/decision/study_inputs.json')['groups']
config=jread('model_data/decision/algorithm.json')
sig=config['demand_reference_MPa']
guard=config['numeric_guard_MPa']
def solve(q):
    rhs=q@B.T-p
    v=np.zeros_like(rhs)
    it=np.zeros(len(q),int)
    for step in range(1,12):
        ix=np.flatnonzero(it==0)
        if not ix.size: break
        ac=k*(v[ix]<g)
        v[ix]=np.linalg.solve(K+ac[:,:,None]*np.eye(len(k)),(rhs[ix]+ac*g)[:,:,None])[:,:,0]
        r=v[ix]@K.T+k*np.minimum(v[ix]-g,0)-rhs[ix]
        it[ix[np.linalg.norm(r,axis=1)<1.e-7]]=step
    assert np.all(it)
    return v,it
def predict(X,T,Y,lam):
    q=np.vstack([T,X])
    n=len(T)
    def stand(x):return (x-x[:n].mean(0))/x[:n].std(0,ddof=1)
    A=np.column_stack([np.ones(len(q)),stand(q)])
    theta=np.arange(8)*np.pi/4
    S=stand(q@np.array([np.ones(8),2*np.sin(theta),-2*np.cos(theta)])/8)
    knots=np.quantile(S[:n],[.25,.5,.75],axis=0).T
    H=np.maximum(0,S[:,:,None]-knots).reshape(len(q),24)
    H/=np.maximum(H[:n].std(0,ddof=1),1.e-12)
    proj=np.eye(n)-A[:n]@np.linalg.pinv(A[:n])
    R=proj@H[:n]
    b=np.linalg.solve(R.T@R+lam*np.eye(24),R.T@proj@Y)
    a=np.linalg.lstsq(A[:n],Y-H[:n]@b,rcond=None)[0]
    return A[n:]@a+H[n:]@b
def rain(s,e):
    n,t=s.shape
    diff=np.diff(s,axis=1)
    if np.any(diff==0):raise ValueError('Adjacent duplicates require preprocessing')
    ok=(np.abs(diff)>e[:,1:]+e[:,:-1]).all(1)
    turn=np.ones_like(s,dtype=bool)
    turn[:,1:-1]=np.signbit(diff[:,1:])!=np.signbit(diff[:,:-1])
    stack=np.zeros((n,t),int)
    h=np.zeros(n,int)
    D=np.zeros(n)
    radii=np.zeros((n,t-1))
    used=np.zeros(n,int)
    low=np.zeros(n)
    up=np.zeros(n)
    def add(idx,u,v,wt):
        z=np.abs(s[idx,u]-s[idx,v])/sig
        delta=(e[idx,u]+e[idx,v])/sig
        radii[idx,used[idx]]=z
        used[idx]+=1
        full=idx[wt==1] if np.ndim(wt) else np.array([],int)
        if len(full):
            radii[full,used[full]]=z[wt==1]
            used[full]+=1
        D[idx]+=wt*z**5
        low[idx]+=wt*np.maximum(0,z-delta)**5
        up[idx]+=wt*(z+delta)**5
    for j in range(t):
        ix=np.flatnonzero(turn[:,j])
        stack[ix,h[ix]]=j
        h[ix]+=1
        ix=ix[h[ix]>=3]
        while len(ix):
            u,v,w=(stack[ix,h[ix]-d] for d in (3,2,1))
            x=np.abs(s[ix,u]-s[ix,v])
            y=np.abs(s[ix,v]-s[ix,w])
            ok[ix]&=(np.abs(x-y)>e[ix,u]+2*e[ix,v]+e[ix,w])
            shut=x<=y
            ix=ix[shut]
            half=h[ix]==3
            add(ix,u[shut],v[shut],np.where(half,.5,1.))
            stack[ix[half],0]=v[shut][half]
            h[ix]-=np.where(half,1,2)
            stack[ix,h[ix]-1]=j
            ix=ix[h[ix]>=3]
    for j in range(1,h.max()):
        ix=np.flatnonzero(h>j)
        add(ix,stack[ix,j-1],stack[ix,j],.5)
    assert np.all(used==turn.sum(1)-1)
    radii.sort(axis=1)
    return D,np.where(ok,low,0.),np.where(ok,up,np.inf),radii[:,::-1]
def intersect(a,b):
    return np.maximum(a[0],b[0]),np.minimum(a[1],b[1])

def single(x,e):
    d,l,h,r=rain(x,e)
    t=x.shape[1]
    rad=2*e.max(axis=1)/sig
    count=(t-1)/2
    p=d**.2
    var=(16*((e[:,1:-1]**5).sum(1)+.5*(e[:,0]**5+e[:,-1]**5)))**.2/sig
    rt=rad*count**.2
    assert np.all(var<=rt*(1+1.e-12))
    global_pair=(np.maximum(p-rt,0.)**5,(p+rt)**5)
    mixed=(np.maximum(l,np.maximum(p-var,0.)**5),np.minimum(h,(p+var)**5))
    ordered=(.5*(np.maximum(r-rad[:,None],0.)**5).sum(1),.5*((r+rad[:,None])**5).sum(1))
    assert np.all(ordered[0]>=global_pair[0]-1.e-12*global_pair[1])
    assert np.all(ordered[1]<=global_pair[1]*(1+1.e-12))
    return d,global_pair,mixed,ordered,r,rad

def bounds(U,Q,reference=None):
    residual=U@K.T+k*np.minimum(U-g,0)-(Q@B.T-p)
    v=np.linalg.solve(K,residual.reshape(-1,8).T).T.reshape(residual.shape)
    eta=np.sqrt((residual*v).sum(-1))
    x=(U@C.T+S0).swapaxes(-1,-2).reshape(-1,33)
    e=(eta[...,None,:]*beta[:,None]).reshape(-1,33)
    shift=x-.5*(v@C.T).swapaxes(-1,-2).reshape(-1,33)
    d,root,a,b,ra,ea=single(x,e+guard)
    _,_,c,f,rb,eb=single(shift,e*.5+guard)
    if reference is not None:
        assert np.all(f[0]>=b[0]-1.e-12*b[1]) and np.all(f[1]<=b[1]*(1+1.e-12))
        assert np.allclose(.5*(ra**5).sum(1),d,rtol=1.e-12,atol=0.)
        for vec,rad in ((ra,ea),(rb,eb)):
            difference=np.abs(vec.reshape(-1,384,32)-reference[None,:,:])
            assert np.all(difference<=rad.reshape(-1,384,1))
    both=intersect(a,c)
    return d,eta,x,dict(root=root,ordered=b,shifted_ordered=f,combined=both,
               add_original=intersect(both,b),add_shifted=intersect(both,f),
               add_both=intersect(intersect(both,b),f))

def decisions(pair,idx):
    l,h=(x.reshape(-1,384) for x in pair)
    assert (l<=h).all()
    u=h.max(1)
    w=2*(u-l.max(1))/(u+l.max(1))
    row=np.arange(len(u))
    lower=l[row,idx]
    rival=h.copy()
    rival[row,idx]=0.
    y=rival.max(1)
    return w,1-lower/u,np.maximum(0,1-lower/y)

def matched():
    with (args.root/'Extensions/Budgets/All_budgets.csv').open(encoding='utf-8-sig',newline='') as f:
        orders={}
        for q in csv.DictReader(f):
            orders.setdefault((q['path_id'],q['policy']),[]).append(int(q['chosen'])-1)
    records=[]
    for name,Q,U0 in study():
        exact,_=solve(Q)
        truth,_,_,spectrum=rain(C@exact.T+S0[:,None],np.zeros((len(C),33)))
        archive=np.array(jread('reference_data/decision/histories/'+name+'.json')['reference_D'])[:,1]
        assert np.allclose(truth,archive,rtol=1.e-10,atol=1.e-16)
        regimes=len(np.unique(exact[:-1]<g,axis=0))
        predicted=[]
        policies=('uniform','residual','goal')
        for policy in policies:
            order=orders[name,policy][1:]
            assert sorted(order)==list(range(32))
            predicted.append(U0)
            for t in range(1,33):
                ids=np.sort(order[:t])
                vals=(exact[ids]-U0[ids]).T
                predicted.append(U0+np.column_stack([np.interp(np.arange(33),ids,z,period=32) for z in vals]))
        d,_,_,variants=bounds(np.array(predicted),Q,spectrum)
        index=d.reshape(-1,len(C)).argmax(1)
        loss=1-truth[index]/truth.max()
        for method,pair in variants.items():
            W,Rc,Rb=decisions(pair,index)
            l,h=(x.reshape(-1,len(C)) for x in pair)
            outside=(l>truth)|(h<truth)|(l>archive)|(h<archive)
            assert not outside.any()
            for i,policy in enumerate(policies):
                s=slice(33*i,33*(i+1))
                vals=dict(path=name,order=policy,method=method,masks=regimes,
                          comparisons=int(l[s].size),outside=int(outside[s].sum()))
                for rule,R in [('inclusive',Rc),('rival',Rb)]:
                    gate=(W[s]<=.1)&(R[s]<=.05)
                    b=int(np.flatnonzero(gate)[0])
                    vals[rule]=b
                    vals[rule+'_width']=W[s][b]
                    vals[rule+'_bound']=R[s][b]
                    vals[rule+'_loss']=loss[s][b]
                    vals[rule+'_site']=index[s][b]+1
                    assert np.all(loss[s]<=R[s]+1.e-11)
                records.append(vals)
    assert len(records)==72*3*7
    assert sum(x['comparisons'] for x in records)==72*3*7*33*384
    write('ordered_stops.csv',records)
    totals=[]
    for policy in policies:
        old=[r for r in records if r['method']=='combined' and r['order']==policy]
        for method in variants:
            rows=[r for r in records if r['method']==method and r['order']==policy]
            for rule in ('inclusive','rival'):
                q=np.array([r[rule] for r in rows])
                baseline=np.array([r[rule] for r in old])
                if method.startswith('add_'):
                    assert (q<=baseline).all()
                totals.append(dict(order=policy,method=method,rule=rule,queries=sum(q),
                                   earlier=sum(q<baseline),same=sum(q==baseline),later=sum(q>baseline),
                                   switched_queries=sum(r[rule] for r in rows if r['masks']>1),
                                   zero_bound=sum(r[rule+'_bound']==0. for r in rows),
                                   max_loss=max(r[rule+'_loss'] for r in rows)))
    write('ordered_summary.csv',totals)

def study():
    global K,k,g,p,B,C,S0,beta
    for group,lam in zip(groups,[.01,1,.01,.01,.01,1]):
        m=group['operator']
        K,k,g,p,B,C,S0=[np.array(m[x]) for x in ('K','kc','gap','p','B','C','S0')]
        beta=np.sqrt((C*np.linalg.solve(K,C.T).T).sum(1))
        T=np.array(group['training_Q'])
        Y,_=solve(T)
        for path in group['paths']:
            Q=np.array(path['Q'])
            yield path['id'],Q,predict(Q,T,Y,lam)

def cycles(x):
    turns=np.where(np.r_[True,np.diff(np.sign(np.diff(x)))!=0,True])[0]
    stack=[]
    for t in turns:
        stack.append(t)
        while len(stack)>=3:
            a,b,c=stack[-3:]
            if abs(x[a]-x[b])>abs(x[b]-x[c]):break
            if len(stack)==3:
                yield a,b,.5
                stack.pop(0)
            else:
                yield a,b,1.
                del stack[-3:-1]
    for a,b in zip(stack,stack[1:]):yield a,b,.5
def acquire(Q,U0,method):
    selected=[]
    U=U0.copy()
    corrections=np.zeros_like(U)
    rows=[]
    for step in range(33):
        D,eta,S,variants=bounds(U,Q)
        L,H=variants[method]
        j=int(np.argmax(D))
        w,a,b=decisions((L,H),np.array([j]))
        width,loss,rival=w[0],a[0],b[0]
        if not rows and width<=.1 and rival<=.05:
            rows.append(('rival',step,j,width,rival,L,H,selected.copy()))
        if width<=.1 and loss<=.05:
            assert rows
            rows.append(('inclusive',step,j,width,loss,L,H,selected.copy()))
            return rows
        assert step<32
        score=eta[:-1].copy()
        wt=np.zeros(len(Q))
        for site in np.argsort(-H,kind='stable')[:4]:
            if H[site]<L.max():break
            for i,j,weight in cycles(S[site]):
                value=weight*5*(abs(S[site,i]-S[site,j])/sig)**4*beta[site]*(H[site]-L[site])/max(H[site],np.finfo(float).tiny)
                wt[i]+=value
                wt[j]+=value
        wt[0]+=wt[-1]
        wt=wt[:-1]
        wt=wt+.25*(np.roll(wt,1)+np.roll(wt,-1))
        if wt.max()>0:score*=1+8*wt/wt.max()
        score[selected]=-np.inf
        query=int(score.argmax())
        selected.append(query)
        corrections[query]=solve(Q[query:query+1])[0][0]-U0[query]
        ids=np.sort(selected)
        U=U0+np.column_stack([np.interp(np.arange(33),ids,vals,period=32) for vals in corrections[ids].T])

def online():
    rows=[]
    for name,Q,U0 in study():
        decisions_by_method={m:acquire(Q,U0,m) for m in ('combined','add_both')}
        exact,_=solve(Q)
        ref=rain(C@exact.T+S0[:,None],np.zeros((len(C),33)))[0]
        for method,seq in decisions_by_method.items():
            for rule,count,j,width,loss,L,H,ids in seq:
                outside=int(((L>ref)|(H<ref)).sum())
                observed=1-ref[j]/ref.max()
                assert not outside and observed<=loss+1.e-11
                rows.append(dict(path=name,method=method,rule=rule,queries=count,site=j+1,
                                 width=width,loss_bound=loss,actual_loss=observed,outside=outside,
                                 order=' '.join(str(i+1) for i in ids)))
    assert len(rows)==72*2*2
    write('ordered_online.csv',rows)

if __name__=='__main__':
    online()
    matched()

