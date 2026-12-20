from pathlib import Path
import json
import numpy as np
import pandas as pd
import ast
R=Path(__file__).resolve().parent;OUT=R/'results';OUT.mkdir(exist_ok=True)
tree=ast.parse((R/'analyze_control.py').read_text(encoding='utf-8'));ns={'np':np}
exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef)and n.name in ['cycles','demand']],type_ignores=[]),'cycle_functions','exec'),ns)
demand=ns['demand']
plots={};summary=[];rows=[]
for p in sorted((R/'thickness').glob('*/native_thickness_stress.csv')):
    name=p.parent.name;df=pd.read_csv(p);path=df[df.path_index>=0];z=np.sort(path.z.unique());ids=np.sort(path.xy_id.unique());t=np.arange(path.path_index.max()+1)/(path.path_index.max());xyz=path[(path.path_index==0)&(path.z==z[0])].sort_values('xy_id')[['x','y']].to_numpy()
    S=np.stack([path[path.z==zz].pivot(index='path_index',columns='xy_id',values='S11').loc[:,ids].to_numpy()for zz in z],axis=2)
    dz=np.diff(z);x=z-4
    membrane=np.sum(dz*(S[:,:,:-1]+S[:,:,1:])/2,axis=2)/8
    moment=np.sum(dz*((2*x[:-1]+x[1:])*S[:,:,:-1]+(x[:-1]+2*x[1:])*S[:,:,1:])/6,axis=2)
    slope=moment/(8**3/12)
    linear=membrane[:,:,None]+slope[:,:,None]*x
    residual=S-linear
    I=lambda V:np.sum(dz*(V[:,:,:-1]**2+V[:,:,:-1]*V[:,:,1:]+V[:,:,1:]**2)/3,axis=2)
    inc=S-S[0:1];inc_res=residual-residual[0:1]
    rel=np.sqrt(I(inc_res).sum(axis=0)/np.maximum(I(inc).sum(axis=0),1e-300))
    common=np.array([0.,2.,4.,6.,8.]);C=np.empty((*S.shape[:2],len(common)))
    for i in range(S.shape[0]):
        for j in range(S.shape[1]):C[i,j]=np.interp(common,z,S[i,j])
    Dc=np.stack([demand(C[:,:,k])for k in range(len(common))],axis=1)
    Dnative=np.stack([demand(S[:,:,k])for k in range(len(z))],axis=1)
    Dmem=demand(membrane);Dsurface_linear=demand(membrane+4*slope);Dmid=demand(C[:,:,2]);Dsurf=demand(C[:,:,-1])
    rmean=np.sum(dz*(residual[:,:,:-1]+residual[:,:,1:])/2,axis=2)/8
    rmoment=np.sum(dz*((2*x[:-1]+x[1:])*residual[:,:,:-1]+(x[:-1]+2*x[1:])*residual[:,:,1:])/6,axis=2)
    for j,xy in enumerate(xyz):
        for k,zz in enumerate(common):rows.append({'case':name,'xy_id':int(ids[j]),'x_mm':xy[0],'y_mm':xy[1],'z_mm':zz,'D5':Dc[j,k],'stress_range_MPa':np.ptp(C[:,j,k]),'native_layer':bool(np.any(np.isclose(z,zz,atol=1e-8))),'incremental_linear_profile_residual_relative_L2':rel[j]})
    critical=np.argmax(Dsurf);midcrit=np.argmax(Dmid)
    rec={'case':name,'xy_sites':len(ids),'native_z_mm':z.tolist(),'common_z_mm':common.tolist(),'maximum_projection_mean_residual_MPa':float(abs(rmean).max()),'maximum_projection_first_moment_residual_N':float(abs(rmoment).max()),'median_incremental_profile_relative_L2_residual':float(np.median(rel)),'maximum_incremental_profile_relative_L2_residual':float(rel.max()),'exterior_critical_xyz':[*xyz[critical],8.],'exterior_critical_profile_relative_L2_residual':float(rel[critical]),'midplane_critical_xyz':[*xyz[midcrit],4.],'midplane_critical_profile_relative_L2_residual':float(rel[midcrit]),'midplane_Dmax':float(Dmid.max()),'membrane_projection_Dmax':float(Dmem.max()),'surface_Dmax':float(Dsurf.max()),'surface_linear_projection_Dmax':float(Dsurface_linear.max()),'critical_site_membrane_history_range_MPa':float(np.ptp(membrane[:,critical])),'critical_site_bending_surface_history_range_MPa':float(np.ptp(4*slope[:,critical])),'critical_site_midplane_history_range_MPa':float(np.ptp(C[:,critical,2])),'critical_site_exterior_history_range_MPa':float(np.ptp(C[:,critical,-1]))}
    summary.append(rec);plots[name]={'S':S,'z':z,'xy':xyz,'t':t,'common_z':common,'common_S':C,'common_D5':Dc,'native_D5':Dnative,'membrane':membrane,'slope':slope,'linear':linear,'residual':residual,'profile_relative_residual':rel,'surface_critical_index_1based':int(critical+1),'mid_critical_index_1based':int(midcrit+1)}
pd.DataFrame(rows).to_csv(OUT/'thickness_common_site_demand.csv',index=False)
def conv(v):return v.tolist()if isinstance(v,np.ndarray)else v.item()
(OUT/'thickness_analysis.json').write_text(json.dumps({'cases':summary,'definition':'A through-thickness mean and linear bending projection of the piecewise-linear native nodal S11 profile. Residuals are measured and retained; mid-plane stress is not assumed equal to membrane stress. Common z=0,2,4,6,8 use interpolation where not native.'},indent=2,default=conv))
(OUT/'thickness_plot_data.json').write_text(json.dumps(plots,default=conv))
print(json.dumps(summary,indent=2,default=conv))

