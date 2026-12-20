from pathlib import Path
import sys
import online as o
import csv,time,platform
np=o.np
from time import perf_counter as clock
def batch(method):
    queries=0
    verified=[]
    maps=0
    tests=0
    for group,lam in zip(o.groups,[.01,1,.01,.01,.01,1]):
        m=group['operator']
        o.K,o.k,o.g,o.p,o.B,o.C,o.S0=[np.array(m[x]) for x in ('K','kc','gap','p','B','C','S0')]
        K,k,g,p,B,C=o.K,o.k,o.g,o.p,o.B,o.C
        o.beta=np.sqrt((C*np.linalg.solve(K,C.T).T).sum(1))
        if method in ('local','box'):
            T=np.array(group['training_Q'])
            Y,_=o.solve(T)
            queries+=27
        if method=='screen':
            inv=np.linalg.solve(K+np.diag(k),B)
        cache={}
        for path in group['paths']:
            q=np.array(path['Q'])
            if method in ('local','box'):
                u=o.predict(q,T,Y,lam)
                ids,i,width,loss,L,H=o.run(q,u,method,'cycle')
                queries+=len(ids)
            else:
                x=q[:-1]
                if method=='cold':
                    u=o.solve(x)[0]
                    queries+=len(x)
                if method=='screen':
                    u=x@inv.T
                    bad=np.any(u>g,axis=1)
                    if bad.any():u[bad]=o.solve(x[bad])[0]
                    queries+=bad.sum()
                if method=='cache':
                    u=[]
                    for load in x:
                        vec=np.r_[load,1.]
                        for mask,A in cache.items():
                            tests+=1
                            cur=A@vec
                            if tuple(cur<g)==mask:break
                        else:
                            queries+=1
                            mask=tuple(g>0)
                            for _ in range(40):
                                if mask not in cache:
                                    kk=k*np.array(mask)
                                    cache[mask]=np.linalg.solve(K+np.diag(kk),np.column_stack((B,kk*g-p)))
                                    maps+=1
                                cur=cache[mask]@vec
                                if tuple(cur<g)==mask:break
                                mask=tuple(cur<g)
                            else:raise ArithmeticError
                        u.append(cur)
                    u=np.array(u)
                u=np.vstack([u,u[0]])
                ids,i,width,loss,L,H=o.run(q,u,'local','cycle')
                assert not ids
            verified.append((L,H,i))
    return queries,maps,tests,verified
def check(data):
    for path,(L,H,i) in zip((p for group in o.groups for p in group['paths']),data):
        d=np.asarray(o.jread('reference_data/decision/histories/'+path['id']+'.json')['reference_D'])[:,1]
        assert np.all(L<=d) and np.all(H>=d) and d[i]>=.95*max(d)
methods=['cold','screen','cache','local','box']
for m in methods:check(batch(m)[-1])
rows=[]
for rep in range(5):
    for position,m in enumerate(methods[rep:]+methods[:rep]):
        start=clock()
        q,b,t,certs=batch(m)
        elapsed=clock()-start
        check(certs)
        rows.append([rep+1,position+1,m,elapsed,q,b,t])
    print(rep+1,flush=True)
with (o.out/'ring_times.csv').open('w',encoding='utf8',newline='') as f:
    w=csv.writer(f)
    w.writerow(['repeat','position','method','time_s','solves_or_misses','maps','cache_tests'])
    w.writerows(rows)
for m in methods:
    t=[r[3] for r in rows if r[2]==m]
    print(m,np.median(t),min(t),max(t))
