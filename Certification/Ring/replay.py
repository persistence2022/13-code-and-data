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
orders={}
for row in csv.DictReader(io.StringIO(read('Extensions/Budgets/All_budgets.csv'))):
    orders.setdefault((row['path_id'],row['policy']),[]).append(row)
assert len(orders)==216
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
def checks(pair,idx,reference):
    l,h=(z.reshape(-1,384) for z in pair)
    assert (l<=h).all()
    err=np.maximum(l-reference,reference-h)
    assert err.max()<1.e-11*max(1.e-12,reference.max()),err.max()
    lower=l[np.arange(len(idx)),idx]
    top=h.max(1)
    width=2*(top-l.max(1))/(top+l.max(1))
    loss=1-lower/top
    rival=h.copy()
    rival[np.arange(len(idx)),idx]=0
    box=np.maximum(0,1-lower/rival.max(1))
    return width,loss,box,int((err>0).sum())
def first(mask):
    return int(np.flatnonzero(mask)[0])
def stops(width,loss):
    return first((width<=.10)&(loss<=.05))
results=[]
n_wrong=0
n_exceed=0
maxdiff=0.
max_u=0.
max_d=0.
for group,lam in zip(groups,[.01,1,.01,.01,.01,1]):
    m=group['operator']
    K,k,g,p,B,C,S0=[np.array(m[key]) for key in ('K','kc','gap','p','B','C','S0')]
    T=np.array(group['training_Q'])
    Y,_=solve(T)
    dual=np.linalg.solve(K,C.T).T
    beta=np.sqrt((C*dual).sum(1))
    for path in group['paths']:
        key=path['id']
        Q=np.array(path['Q'])
        U,steps=solve(Q)
        z=jread('reference_data/decision/histories/'+key+'.json')
        max_u=max(max_u,np.max(np.abs(U-np.asarray(z['reference_U']))))
        U0=predict(Q,T,Y,lam)
        stress=C@U.T+S0[:,None]
        ref=rain(stress,np.zeros_like(stress))[0]
        max_d=max(max_d,np.max(np.abs(ref-np.array(z['reference_D'])[:,1])))
        pred=[]
        orderlabels=('uniform','residual','goal')
        for policy in orderlabels:
            rows=orders[key,policy]
            ch=np.array([int(r['chosen'])-1 for r in rows[1:]])
            assert sorted(ch)==list(range(32))
            pred.append(U0)
            for b in range(1,33):
                ids=np.sort(ch[:b])
                f=np.arange(33)
                correction=np.column_stack([np.interp(f,ids,vals,period=32) for vals in (U[ids]-U0[ids]).T])
                pred.append(U0+correction)
        u=np.array(pred)
        res=u@K.T+k*np.minimum(u-g,0)-(Q@B.T-p)
        v=np.linalg.solve(K,res.reshape(-1,8).T).T.reshape(res.shape)
        eta=np.sqrt((res*v).sum(2))
        S=(u@C.T+S0).transpose(0,2,1).reshape(-1,33)
        E=(beta[None,:,None]*eta[:,None,:]).reshape(-1,33)
        D,root,var,local=intervals(S,E+guard)
        idx=D.reshape(-1,384).argmax(1)
        S2=S-.5*(v@C.T).transpose(0,2,1).reshape(-1,33)
        _,_,var2,shift=intervals(S2,.5*E+guard)
        variants={'root':root,'variable':var,'hybrid':local,'variable_hybrid':intersect(var,local),
                  'shift_intersection':intersect(local,shift),
                  'combined':intersect(intersect(var,local),intersect(var2,shift))}
        tests={nm:checks(pair,idx,ref) for nm,pair in variants.items()}
        n_exceed+=sum(q[-1] for q in tests.values())
        for ip,policy in enumerate(orderlabels):
            rows=orders[key,policy]
            sl=slice(ip*33,(ip+1)*33)
            rec=dict(path=key,policy=policy,compressed_first=int((steps[:32]==1).sum()),masks=len(np.unique(U[:32]<g,axis=0)),two_steps=int((steps[:32]==2).sum()),three_steps=int((steps[:32]==3).sum()))
            for nm,(width,loss,box,_) in tests.items():
                rec[nm]=stops(width[sl],loss[sl])
                if nm=='combined':
                    rec['combined_loss']=1-ref[idx[sl][rec[nm]]]/ref.max()
                if nm in ('hybrid','root'):
                    prefix='root' if nm=='root' else ''
                    for field,calc in [('width',width),('loss',loss)]:
                        data=np.array([float(r[prefix+field]) for r in rows])
                        maxdiff=max(maxdiff,float(np.max(np.abs(data-calc[sl]))))
                    official=stops(np.array([float(r[prefix+'width']) for r in rows]),np.array([float(r[prefix+'loss']) for r in rows]))
                    n_wrong+=official!=rec[nm]
                if nm=='hybrid':
                    rec['width_only']=first(width[sl]<=.1)
                    rec['loss_only']=first(loss[sl]<=.05)
                    rec['implied_width']=first(width[sl]<=2/39)
                    rec['box']=stops(width[sl],box[sl])
                    rec['box_zero']=int(box[sl][rec[nm]]==0)
                    rec['lost_after_pass']=int(np.any(np.diff(((width[sl]<=.10)&(loss[sl]<=.05)).astype(int))<0))
                    rec['realized_width_only']=1-ref[idx[sl][rec['width_only']]]/ref.max()
                    rec['realized_joint']=1-ref[idx[sl][rec[nm]]]/ref.max()
            results.append(rec)
    print(m['operator_id'], 'done',flush=True)
assert n_wrong==0 and max_u<1.e-10 and max_d<1.e-10,(n_wrong,max_u,max_d)
with (out/'replay_by_path.csv').open('w',newline='',encoding='utf-8-sig') as f:
    writer=csv.DictWriter(f,fieldnames=list(results[0]))
    writer.writeheader()
    writer.writerows(results)
print('max |u - archived|, |D - archived|, absolute width/loss deviation, first-stop discrepancies, interval overshoots',max_u,max_d,maxdiff,n_wrong,n_exceed)
for policy in orderlabels:
    for switch in (False,True,None):
        rows=[r for r in results if r['policy']==policy and (switch is None or (r['masks']>1)==switch)]
        print(policy,'switch',switch,len(rows),{k:sum(r[k] for r in rows) for k in list(rows[0])[2:]})
print('implied width differs',sum(r['implied_width']!=r['hybrid'] for r in results))
