from pathlib import Path
import os, sys, csv, itertools, json
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
HERE=Path(__file__).resolve().parent
DATA=HERE.parents[1]/"Code_and_Data"
MATERIALS=DATA/"reference_data/engineering/contact/results/mesh_material_demands.csv"
CONFIG=DATA/"models/engineering/models/contact/engineering_protocol.json"
law=json.loads(CONFIG.read_text(encoding='utf-8-sig'))
assert law["elasticity"]["plane_stress"] and law["demand_reference_MPa"] == 100
assert law["geometry_mm"]==dict(length=64,height=8,width=32)
assert law["bolt_preload_N"]==1000 and law["bolt_stiffness_N_per_mm"]==100000
assert law["bolt_area_mm2"]==58 and law["foundation_stiffness_N_per_mm3"]==26250
assert law["bolt_x_mm"]==[-16,16] and law['elasticity']['E_MPa']==210000 and law['elasticity']['poisson']==0.3
xs=law["stress_x_mm"]
ys=law["stress_y_mm"]
assert xs==list(np.arange(-30.5,30,2)) and ys==[1.5,4.5,6.5]
coords=[(x,y) for y in ys for x in xs]+[(-16,8),(16,8)]
assert len(coords)==95 and coords[84:86]==[(13.5,6.5),(15.5,6.5)]
families=['phase_coupled','harmonic_mixture','biased_cycle']
with MATERIALS.open(encoding='utf-8-sig') as file:
    existing={(a['path'],int(a['ny']),int(a['site'])):a for a in csv.DictReader(file)}
assert len(existing)==855
def rain(sig):
    sig=sig[np.r_[True,np.diff(sig)!=0]]
    if len(sig)<2:return 0.,0.
    stack=[]; D3=D5=0.
    turn=np.r_[sig[0],sig[1:-1][np.diff(sig)[1:]*np.diff(sig)[:-1]<0],sig[-1]]
    for r in turn:
        stack.append(r)
        while len(stack)>2 and abs(stack[-1]-stack[-2])>=abs(stack[-2]-stack[-3]):
            x=abs((stack[-3]-stack[-2])/100)
            w=.5 if len(stack)==3 else 1.
            D3+=w*x**3; D5+=w*x**5
            if len(stack)==3:del stack[0]
            else:del stack[-3:-1]
    residual=np.abs(np.diff(stack))/100
    return D3+.5*np.sum(residual**3),D5+.5*np.sum(residual**5)

def loads():
    t=np.linspace(0,2*np.pi,65)
    A=[2100*np.sin(t),1000*np.sin(t+.55),700*np.sin(2*t+.20)]
    B=[1700*np.sin(t)+400*np.sin(2*t),1250*np.cos(t),1100*np.sin(3*t+.45)]
    C=[400+1700*np.sin(t),1150*np.sin(t+1.1),950*np.sin(2*t-.65)]
    Q=np.column_stack([np.hstack([a[k] for a in (A,B,C)]) for k in range(3)]+[np.ones(195)])
    for i in (0,65,130):Q[i+64]=Q[i]
    return Q

def go(n):
    nx=8*n; ny=n; N=nx+1; M=(ny+1)*2; h=8/ny
    D=210000/(1-.3**2)*np.array([[1,.3,0],[.3,1,0],[0,0,.35]])
    def deriv(x,y):
        a,b=np.array([0,0,1,1]),np.array([0,1,0,1]);B=np.zeros((3,8))
        B[0,::2]=B[2,1::2]=(2*a-1)*(1-b+(2*b-1)*y)/h
        B[1,1::2]=B[2,::2]=(2*b-1)*(1-a+(2*a-1)*x)/h
        return B
    k=np.zeros((8,8))
    for x,y in itertools.product([.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)],repeat=2):
        z=deriv(x,y);k+=z.T@D@z*h*h*32/4
    sl=np.zeros((2*M,2*M))
    for j in range(n):
        ind=np.r_[0:4,M:M+4]+2*j;sl[np.ix_(ind,ind)]+=k
    diag=np.repeat((sl[:M,:M]+sl[M:,M:])[None],N,axis=0)
    diag[0]=sl[:M,:M];diag[-1]=sl[M:,M:]
    diag[[2*n,6*n],-1,-1]+=1e5
    off=sl[:M,M:]
    first=off.copy();first[0,:]=0.
    diag[0,0,:]=0.;diag[0,:,0]=0.;diag[0,0,0]=1.
    diagonal=diag.copy()
    x=np.linspace(-32,32,N);w=np.ones(N)*h;w[[0,-1]]*=.5
    L=np.array([np.ones(N),x/32,np.cos(x*np.pi/32)]).T
    L[:,2]-=w@L[:,2]/sum(w);L*=w[:,None];L/=np.abs(L).sum(axis=0)
    rhs=np.zeros((N,M,4+N));rhs[:,-1,:3]=L;rhs[[2*n,6*n],-1,3]=-1000
    rhs[:,1,4:]=np.eye(N)
    V=np.zeros_like(diagonal)
    for i in range(N):
        Z=first if i==0 else off
        V[i]=np.linalg.inv(diagonal[i]);rhs[i]=V[i]@rhs[i]
        if i+1<N:
            diagonal[i+1]-=Z.T@V[i]@Z
            rhs[i+1]-=Z.T@rhs[i]
    for i in range(N-2,-1,-1):
        rhs[i]-=V[i]@(first if i==0 else off)@rhs[i+1]
    G=rhs[:,1,4:]
    Q=loads()
    k=26250*32*w
    disp=Q@rhs[:,1,:4].T;f=np.zeros_like(disp)
    for i,a in enumerate(disp):
        active=np.ones(N,bool)
        for j in range(100):
            fi=np.zeros(N)
            fi[active]=np.linalg.solve((G+np.diag(1/k))[np.ix_(active,active)],-a[active])
            new=a+G@fi<0
            if np.all(new==active):break
            active=new
        else:raise RuntimeError('contact iteration failed')
        f[i]=fi
    U=rhs@np.column_stack((Q,f)).T
    assert np.max(np.abs(U[0,0,:]))==0.
    contact_error=abs(f+np.minimum(U[:,1,:].T,0)*k).max()
    residual=diag@U
    residual[0]+=first@U[1];residual[1]+=first.T@U[0]
    residual[1:-1]+=off@U[2:];residual[2:]+=off.T@U[1:-1]
    residual[:,1,:]+=np.minimum(U[:,1,:],0)*k[:,None]
    residual[:,-1,:]-=L@Q[:,:3].T
    residual[[2*n,6*n],-1,:]+=1000
    imbalance=np.max(abs(residual))
    assert imbalance<1.e-7 and contact_error<1.e-7
    recovery='right_top left_top right_bottom left_bottom average'.split() if n%16==0 else ['interior']
    results=[];detail=[];checks=[]
    for mode in recovery:
        S=[]
        for x,y in coords[:93]:
            xx=(x+32)*n/8;yy=y*n/8
            i,j=int(xx),int(yy)
            assert xx==(x+32)/h or abs(xx-(x+32)/h)<1e-12
            ix=[i-1,i] if xx==i else [i];iy=[j-1,j] if yy==j else [j]
            assert (len(ix)==len(iy)==2)==(n%16==0)
            if mode!='average':
                ix=[ix[0] if 'left' in mode else ix[-1]]
                iy=[iy[0] if 'bottom' in mode else iy[-1]]
            vals=[]
            for a,b in itertools.product(ix,iy):
                assert 0<=xx-a<=1 and 0<=yy-b<=1
                vals.append(D[0]@deriv(xx-a,yy-b)@U[a:a+2,2*b:2*b+4,:].reshape(8,-1))
            S.append(np.mean(vals,axis=0))
        S.extend(U[[2*n,6*n],-1,:]*1e5/58)
        for fid,fam in enumerate(families):
            sig=np.array(S)[:,65*fid:65*(fid+1)]
            d3,d5=np.array([rain(s) for s in sig]).T
            span=np.ptp(sig,axis=1)
            icoarse=1+int(np.argmax([float(existing[fam,4,j]['D5']) for j in range(1,96)]))
            coarse=float(existing[fam,4,icoarse]['D5'])
            maximum=max(d5)
            ibest=int(np.argmax(d5))+1
            results.append([fam,nx,ny,mode,ibest,maximum,icoarse,d5[icoarse-1]/maximum,abs(coarse/maximum-1),d5[84]/maximum,d5[85]/maximum,d5[94]/maximum,imbalance,contact_error])
            for j,(x,y) in enumerate(coords):
                detail.append([fam,nx,ny,mode,j+1,x,y,d3[j],d5[j],span[j]])
            if n in (4,8,12):
                ref=[existing[fam,n,j+1] for j in range(95)]
                assert all((float(t['x_mm']),float(t['y_mm']))==c for t,c in zip(ref,coords))
                df=np.array([[float(t[k])for k in ('D3','D5','stress_range_MPa')] for t in ref]).T
                delta=np.max(abs(df-[d3,d5,span]),axis=1)
                assert ibest==np.argmax(df[1])+1 and max(delta/df.max(axis=1))<1.e-8
                checks.append([fam,nx,ny,ibest,df[1].max(),maximum,abs(maximum/df[1].max()-1),*delta,*list(delta/df.max(axis=1))])
    return results,detail,checks
def output(name,header,rows):
    with (destination/name).open('w',encoding='utf-8',newline='') as file:
        writer=csv.writer(file);writer.writerow(header.split());writer.writerows(rows)
if __name__=='__main__':
    destination = Path(sys.argv[1]) if len(sys.argv)>1 else HERE
    destination.mkdir(parents=True,exist_ok=True)
    results=[];detail=[];checks=[]
    for n in [4,8,12,14,16,18,20,22,24,26,28,30,32,36,40,44,48]:
        a,b,c=go(n); results+=a;detail+=b;checks+=c
    assert len(results)==87 and len(detail)==8265 and len(checks)==9
    output('Mesh_Summary.csv','family nx ny recovery controlling_id peak_D5 coarse_id coarse_retention peak_relative_difference coarse85_ratio coarse86_ratio bolt95_ratio equilibrium_inf_N contact_inf_N',results)
    output('Fixed_Point_Demands.csv','family nx ny recovery site x_mm y_mm D3 D5 range_MPa',detail)
    output('Comparison_to_Manuscript.csv','family nx ny controlling_id published_peak_D5 probe_peak_D5 relative_peak_error max_abs_D3 max_abs_D5 max_abs_range_MPa max_abs_D3_over_ref_peak max_abs_D5_over_ref_peak max_abs_range_over_ref_peak',checks)



