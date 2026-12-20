from pathlib import Path
import numpy as np
import pandas as pd
from verify_science import read,demand,scaled,verify_continuum

def verify_continuum_all(root,data=None):
    root=Path(root);data=Path(data)if data else root/'reference_data/continuum';result=verify_continuum(root,data);maximum=0.;histories=0
    for name in ['nosep_h2_n65','nosep_h4d3_n65','nosep_h1_n65']:
        tab=pd.read_csv(data/'runs'/name/'fixed_material_stress.csv');stored=pd.read_csv(data/'results'/(name+'_material_metrics.csv'))
        for z in [4,8]:
            t=tab[(tab.path_index>=0)&(tab.z==z)];nodes=t[t.path_index==0].sort_values(['x','y']).node.to_numpy();S=t.pivot(index='path_index',columns='node',values='S11').loc[:,nodes].to_numpy();D=demand(S,100);want=stored[stored.z_mm==z].sort_values('site_index');maximum=max(maximum,scaled(D,want[['D3','D5']].to_numpy()));histories+=len(nodes)
            coords=t[t.path_index==0].set_index('node').loc[nodes,['x','y']].to_numpy();assert np.array_equal(coords,want[['x_mm','y_mm']].to_numpy())
    assert maximum<1e-12
    plot=read(data/'results/thickness_plot_data.json');maxProjection=maxThickness=0.;through=0
    for file in sorted((data/'thickness').glob('*/native_thickness_stress.csv')):
        t=pd.read_csv(file);t=t[t.path_index>=0];z=np.sort(t.z.unique());ids=np.sort(t.xy_id.unique());S=np.stack([t[t.z==v].pivot(index='path_index',columns='xy_id',values='S11').loc[:,ids].to_numpy()for v in z],axis=2);dz=np.diff(z);x=z-4
        membrane=np.sum(dz*(S[:,:,:-1]+S[:,:,1:])/2,axis=2)/8;moment=np.sum(dz*((2*x[:-1]+x[1:])*S[:,:,:-1]+(x[:-1]+2*x[1:])*S[:,:,1:])/6,axis=2);slope=moment/(8**3/12);expected=plot[file.parent.name]
        maxProjection=max(maxProjection,scaled(membrane,expected['membrane']),scaled(slope,expected['slope']))
        common=np.asarray(expected['common_z']);C=np.empty((len(S),len(ids),len(common)))
        for ti in range(len(S)):
            for j in range(len(ids)):C[ti,j]=np.interp(common,z,S[ti,j])
        D=np.stack([demand(C[:,:,k],100)[:,1]for k in range(len(common))],axis=1);maxThickness=max(maxThickness,scaled(D,expected['common_D5']));through+=D.size
    assert max(maxProjection,maxThickness)<1e-10
    result.update(control_material_histories=histories,maximum_control_D_difference=maximum,thickness_material_layer_histories=through,maximum_thickness_projection_difference=maxProjection,maximum_thickness_D_difference=maxThickness);return result
