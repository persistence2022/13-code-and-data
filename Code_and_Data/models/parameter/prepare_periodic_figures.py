from pathlib import Path
import json
import numpy as np
import os
ROOT=Path(os.environ.get('PARAMETER_ROOT',str(Path(__file__).resolve().parent)))
def main():
    raw=json.loads((ROOT/'results/periodic_full/periodic_comparison.json').read_text())
    maps=[]; summaries=[]
    for op in ['O3','O4']:
        rr=sorted([r for r in raw['records'] if r['operator_id']==op],key=lambda z:z['phase_degrees'])
        phases=[r['phase_degrees'] for r in rr]; a=rr[0]['amplitude']; out={'operator_id':op,'phase_degrees':phases+[360],'amplitude':a}
        fields=['periodic_Dmax','finite_Dmax','periodic_to_finite_ratio','periodic_closed_Dmax','periodic_point','periodic_bolt','finite_point','finite_bolt','periodic_closed_selected_regret','finite_closed_selected_regret','controller_sets_disjoint']
        arrays={k:np.stack([r[k] for r in rr],axis=1) for k in fields}
        for k,v in arrays.items():out[k]=np.concatenate([v,v[:,0:1,:]],axis=1).tolist()
        summaries.append({'operator_id':op,'unique_cells':len(a)*len(phases),'by_exponent':[]})
        for mi,m in enumerate([3,5]):
            ratio=arrays['periodic_to_finite_ratio'][:,:,mi]; imax=np.unravel_index(np.argmax(ratio),ratio.shape)
            amp=arrays['periodic_Dmax'][:,:,mi]/arrays['periodic_closed_Dmax'][:,:,mi]
            iminamp=np.unravel_index(np.argmin(amp),amp.shape);imaxamp=np.unravel_index(np.argmax(amp),amp.shape)
            delta=arrays['periodic_closed_selected_regret'][:,:,mi]-arrays['finite_closed_selected_regret'][:,:,mi]
            summaries[-1]['by_exponent'].append({'m':m,'periodic_to_finite_min':float(ratio.min()),'periodic_to_finite_max':float(ratio.max()),'periodic_to_finite_maximum_at':{'phase_degrees':phases[imax[1]],'amplitude':a[imax[0]],'periodic_Dmax':float(arrays['periodic_Dmax'][imax+(mi,)]),'finite_Dmax':float(arrays['finite_Dmax'][imax+(mi,)])},'different_controlling_sets_count':int(arrays['controller_sets_disjoint'][:,:,mi].sum()),'different_controlling_bolt_count':int(np.sum(arrays['periodic_bolt'][:,:,mi]!=arrays['finite_bolt'][:,:,mi])),'periodic_closed_selected_regret_max':float(arrays['periodic_closed_selected_regret'][:,:,mi].max()),'periodic_minus_finite_regret_min':float(delta.min()),'periodic_minus_finite_regret_max':float(delta.max()),'periodic_unilateral_to_closed_min':float(amp.min()),'periodic_unilateral_to_closed_max':float(amp.max()),'periodic_suppression_cells_tolerance_1e_10':int(np.sum(amp<1-1e-10)),'periodic_minimum_ratio_at':{'phase_degrees':phases[iminamp[1]],'amplitude':a[iminamp[0]],'unilateral_Dmax':float(arrays['periodic_Dmax'][iminamp+(mi,)]),'closed_Dmax':float(arrays['periodic_closed_Dmax'][iminamp+(mi,)])},'periodic_maximum_ratio_at':{'phase_degrees':phases[imaxamp[1]],'amplitude':a[imaxamp[0]],'unilateral_Dmax':float(arrays['periodic_Dmax'][imaxamp+(mi,)]),'closed_Dmax':float(arrays['periodic_closed_Dmax'][imaxamp+(mi,)])}})
        maps.append(out)
    (ROOT/'figures/periodic_comparison_data.json').write_text(json.dumps({'analysis_role':raw['analysis_role'],'maps':maps,'summary':summaries},indent=2))
    (ROOT/'results/periodic_comparison_summary.json').write_text(json.dumps(summaries,indent=2))
    print(json.dumps(summaries,indent=2))
if __name__=='__main__':main()
