from pathlib import Path
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
import sys, csv, zipfile, json, io
out=Path(__file__).resolve().parent
import argparse,time
cli=argparse.ArgumentParser()
cli.add_argument('root',nargs='?',type=Path,default=out.parents[1])
cli.add_argument('--out',type=Path,default=out/'rerun')
args=cli.parse_args()
src=args.root
out=args.out
out.mkdir(exist_ok=True,parents=True)
def read(path):return (src/path).read_text(encoding='utf-8-sig')
def jread(path):
    return json.loads(read('Code_and_Data/'+path))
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
    low=np.zeros(n)
    up=np.zeros(n)
    def add(idx,u,v,wt):
        z=np.abs(s[idx,u]-s[idx,v])/sig
        delta=(e[idx,u]+e[idx,v])/sig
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
    return D,np.where(ok,low,0.),np.where(ok,up,np.inf)
def intervals(s,e):
    pred,localL,localH=rain(s,e)
    p=pred**.2
    rho=2*16**.2*e.max(1)/sig
    rvar=(16*((e[:,1:-1]**5).sum(1)+.5*(e[:,0]**5+e[:,-1]**5)))**.2/sig
    assert np.all(rvar<=rho*(1+1.e-12))
    lo=np.maximum(0,p-rho)**5
    hi=(p+rho)**5
    lv=np.maximum(0,p-rvar)**5
    hv=(p+rvar)**5
    return pred,(lo,hi),(lv,hv),(np.maximum(lo,localL),np.minimum(hi,localH))
def intersect(a,b):
    return np.maximum(a[0],b[0]),np.minimum(a[1],b[1])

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
def run(Q,U0,variant,rank):
    selected=[]
    U=U0.copy()
    corrections=np.zeros_like(U)
    for step in range(33):
        res=U@K.T+k*np.minimum(U-g,0)-(Q@B.T-p)
        v=np.linalg.solve(K,res.T).T
        eta=np.sqrt((res*v).sum(1))
        S=C@U.T+S0[:,None]
        E=beta[:,None]*eta[None,:]
        D,root,var,local=intervals(S,E+guard)
        L,H=local
        if variant!='local':
            shifted=S-.5*(C@v.T)
            _,_,var2,shift=intervals(shifted,.5*E+guard)
            L,H=intersect(intersect(local,var),intersect(shift,var2))
        idx=np.argmax(D)
        width=2*(H.max()-L.max())/(H.max()+L.max())
        rival=H.copy()
        rival[idx]=0.
        loss=max(0,1-L[idx]/(rival.max() if variant=='box' else H.max()))
        if width<=.1 and loss<=.05:
            return selected,idx,width,loss,L,H
        assert step<32
        score=eta[:-1].copy()
        if rank=='cycle':
            wt=np.zeros(len(Q))
            for site in np.argsort(-H,kind='stable')[:4]:
                if H[site]<L.max():break
                for i,j,weight in cycles(S[site]):
                    t=weight*5*(abs(S[site,i]-S[site,j])/sig)**4*beta[site]*(H[site]-L[site])/max(H[site],np.finfo(float).tiny)
                    wt[i]+=t
                    wt[j]+=t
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
if __name__=="__main__":
    records=[]
    for group,lam in zip(groups,[.01,1,.01,.01,.01,1]):
        m=group['operator']
        K,k,g,p,B,C,S0=[np.array(m[key]) for key in ('K','kc','gap','p','B','C','S0')]
        T=np.array(group['training_Q'])
        Y,_=solve(T)
        beta=np.sqrt((C*np.linalg.solve(K,C.T).T).sum(1))
        for path in group['paths']:
            key=path['id']
            Q=np.array(path['Q'])
            U0=predict(Q,T,Y,lam)
            rows=[]
            for mode,rank in [('local','cycle'),('combined','residual'),('combined','cycle'),('box','cycle')]:
                ids,idx,width,loss,L,H=run(Q,U0,mode,rank)
                rows.append((dict(path=key,bounds=mode,priority=rank,queries=len(ids),site=int(idx)+1,width=width,certified_loss=loss,order=' '.join(str(i+1) for i in ids)),L,H))
            truth,_=solve(Q)
            S=C@truth.T+S0[:,None]
            ref=rain(S,np.zeros_like(S))[0]
            for row,L,H in rows:
                row['retention']=ref[row['site']-1]/ref.max()
                row['outside']=int(((L>ref)|(H<ref)).sum())
                assert row['outside']==0 and row['retention']>=.95
                records.append(row)
        print(m['operator_id'],len(records),flush=True)
    with (out/'online.csv').open('w',newline='',encoding='utf-8') as f:
        wr=csv.DictWriter(f,fieldnames=list(records[0]))
        wr.writeheader()
        wr.writerows(records)
    for key in sorted({(r['bounds'],r['priority']) for r in records}):
        results=[r for r in records if (r['bounds'],r['priority'])==key]
        print(key,len(results),sum(r['queries'] for r in results),min(r['retention'] for r in results))
    