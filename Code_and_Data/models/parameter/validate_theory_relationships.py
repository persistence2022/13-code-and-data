from pathlib import Path
import json, math
import numpy as np
from verify_phase_checks import cycles
import os
ROOT=Path(os.environ.get('PARAMETER_ROOT',str(Path(__file__).resolve().parent)))
def D(x,m):return sum(w*r**m for w,r in cycles(x))
def run():
 rng=np.random.default_rng(2026102509);failure=[];checks=0;containment=0.
 for k in range(1200):
  n=int(rng.integers(2,66));x=rng.normal(size=n);y=rng.normal(size=n)
  if k%3==0:x=np.round(x)
  if k%5==0:x[-1]=x[0];y[-1]=y[0]
  if k%7==0:x[:]=x[0]
  for m in [1,1.5,2,3,5]:
   p=D(x,m)**(1/m);q=D(y,m)**(1/m);e=max(abs(x-y));W=(n-1)/2;R=np.ptp(x);b=2*W**(1/m)*e
   L=max(0,p-b)**m;U=(p+b)**m;B=W*((R+2*e)**m-R**m);Li=max(0,D(x,m)-B);Ui=D(x,m)+B
   err=max(Li-L,U-Ui)/max(1,Ui);containment=max(containment,err)
   tests=[abs(p-q)<=D(x-y,m)**(1/m)+1e-10*max(1,p,q),D(x+y,m)**(1/m)<=p+q+1e-10*max(1,p,q),err<=1e-10]
   if not all(tests):failure.append([k,m,tests])
   checks+=1
 maps=[]
 for m in [3,5]:
  z=np.linspace((1/32)**(1/m),1,61);v=np.logspace(-4,0,61);Z,V=np.meshgrid(z,v)
  delta=np.expm1(m*np.log1p(V));wr=(Z+V)**m-np.maximum(Z-V,0)**m;wi=Z**m+delta-np.maximum(0,Z**m-delta)
  assert np.max(wr/wi)<=1+1e-11
  maps.append({'m':m,'z':z.tolist(),'v':v.tolist(),'root_over_integral_width':(wr/wi).tolist()})
 edge=[]
 for m in [1,1.5,3,5]:
  for R,p,e in [(0.,0.,.2),(2.,.5,0.),(2.,.5,.1)]:
   W=16;c=W**(1/m);b=2*c*e;B=W*((R+2*e)**m-R**m)
   root=[max(0,p-b)**m,(p+b)**m];inte=[max(0,p**m-B),p**m+B]
   assert root[0]>=inte[0]-1e-12 and root[1]<=inte[1]+1e-10
   edge.append({'m':m,'R':R,'p':p,'epsilon':e,'root':root,'integral':inte})
 conventional=[]
 for eps in [1e-3,1e-6,0.,-1e-6]:
  x=[0,2,1,2-eps];cs=cycles(x);conventional.append({'epsilon':eps,'history':x,'cycles':cs,'all_half_D3':D(x,3),'full_only_D3':sum(w*r**3 for w,r in cs if w==1)})
 rotation={'first_history':[0,1,-1,0],'D3_first':D([0,1,-1,0],3),'extremum_start':[-1,0,1,-1],'D3_extremum':D([-1,0,1,-1],3)}
 assert rotation['D3_first']==5 and rotation['D3_extremum']==8 and not failure
 local=json.loads((ROOT/'figures/local_interval_example.json').read_text());m=local['m'];W=(local['N']-1)/2;p=local['Dhat']**(1/m);b=2*W**(1/m)*local['epsilon_MPa']/local['sigma_reference_MPa'];r=local['range_MPa']/local['sigma_reference_MPa'];d=2*local['epsilon_MPa']/local['sigma_reference_MPa'];B=W*sum(math.comb(m,k)*r**(m-k)*d**k for k in range(1,m+1))
 recomputed=[max(0,p-b)**m,(p+b)**m,max(0,local['Dhat']-B),local['Dhat']+B]
 expected=[local[k] for k in ['root_lower','root_upper','integral_lower','integral_upper']]
 assert max(abs(np.array(recomputed)-expected))<1e-18
 receipt={'random_pair_exponent_checks':checks,'failures':failure,'maximum_positive_scaled_containment_residual':containment,'edge_cases':edge,'half_cycle_counterexample':conventional,'fixed_start_counterexample':rotation,'local_example_interval_absolute_difference':float(max(abs(np.array(recomputed)-expected))),'status':'PASS','interpretation':'Numerical convention/counterexample checks and independent arithmetic; proof is separate.'}
 (ROOT/'checks/theory_numeric_checks.json').write_text(json.dumps(receipt,indent=2));(ROOT/'figures/dominance_data.json').write_text(json.dumps({'N':33,'maps':maps,'local_example':local},indent=2));print(json.dumps({k:v for k,v in receipt.items() if k not in ['edge_cases','half_cycle_counterexample']},indent=2))
if __name__=='__main__':run()
