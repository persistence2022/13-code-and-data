from pathlib import Path
import argparse, json, math, hashlib, csv
import numpy as np

ROOT=Path(__file__).resolve().parent
def dump(p,obj): p.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
def model(h, name, mode, endpoints=65):
    out=ROOT/'runs'/name;out.mkdir(parents=True,exist_ok=True);(out/'scratch').mkdir(exist_ok=True)
    nodes={};elems={};lookup={};meta={};nid=0;eid=0;plate={};topfacets=[];botfacets=[]
    xs=np.arange(-32,32+h/2,h);ys=np.arange(-16,16+h/2,h)
    def hole(x,y): return any(abs(x-c)<4-1e-8 and abs(y)<4-1e-8 for c in [-16,16])
    for part,z0 in [('LOWER',-8),('UPPER',0)]:
        zs=np.arange(z0,z0+8+h/2,h); pids=[]
        for k in range(len(zs)-1):
            for j in range(len(ys)-1):
                for i in range(len(xs)-1):
                    if hole((xs[i]+xs[i+1])/2,(ys[j]+ys[j+1])/2):continue
                    conn=[]
                    for di,dj,dk in [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]:
                        key=(part,i+di,j+dj,k+dk)
                        if key not in lookup:
                            nid+=1;lookup[key]=nid;nodes[nid]=(round(float(xs[i+di]),9),round(float(ys[j+dj]),9),round(float(zs[k+dk]),9))
                        conn.append(lookup[key])
                    eid+=1;elems[eid]=conn;pids.append(eid)
                    meta[eid]={'part':part,'center':[(xs[i]+xs[i+1])/2,(ys[j]+ys[j+1])/2,(zs[k]+zs[k+1])/2]}
                    if part=='UPPER' and k==0:topfacets.append(eid)
                    if part=='LOWER' and k==len(zs)-2:botfacets.append(eid)
        plate[part]=pids
    nsolid=eid
    uppernodes={n for e in plate['UPPER'] for n in elems[e]};lowernodes={n for e in plate['LOWER'] for n in elems[e]}
    bottom=[n for n in lowernodes if nodes[n][2]==-8]
    top=[n for n in uppernodes if nodes[n][2]==8]
    topweights={n:0. for n in top}
    for e in plate['UPPER']:
        if meta[e]['center'][2]>8-h:
            for n in elems[e][4:]:topweights[n]+=h*h/4
    bolt=[]
    for c in [-16,16]:
        bn=[];be=[]
        for z in [-8,-4,0,4,8]:nid+=1;nodes[nid]=(c,0,z);bn.append(nid)
        for i in range(4):eid+=1;elems[eid]=bn[i:i+2];be.append(eid)
        nid+=1;nodes[nid]=(0,0,0);pret=nid
        
        wash={}
        for part,z in [('UPPER',8),('LOWER',-8)]:
            wash[part]=[e for e in plate[part] if abs(meta[e]['center'][2]-(z-h/2 if part=='UPPER' else z+h/2))<1e-6 and abs(meta[e]['center'][0]-c)<8 and abs(meta[e]['center'][1])<8]
        bolt.append({'x':c,'nodes':bn,'elements':be,'pretension_node':pret,'washers':wash})
    
    probes=[]
    for n in sorted(uppernodes):
        x,y,z=nodes[n]
        if z==4 and x in [-28,-24,-8,-4,0,4,8,24,28] and y in [-12,-8,0,8,12]:
            probes.append({'id':len(probes)+1,'node':n,'xyz':[x,y,z]})
    
    ns=sorted(topweights);area=np.array([topweights[n]for n in ns]);xy=np.array([nodes[n][:2]for n in ns]);
    basis=np.column_stack([np.ones(len(ns)),xy[:,1],-xy[:,0]])
    gram=basis.T@(area[:,None]*basis)
    def forces(q):return area*(basis@np.linalg.solve(gram,np.asarray(q)))
    if mode=='probe':
        Q=[[0,0,0],[4000,0,0],[8000,0,0],[12000,0,0],[8000,30000,60000],[0,0,0]]
        tt=np.linspace(0,1,len(Q))
    else:
        tt=np.linspace(0,1,endpoints)
        Q=np.column_stack([9000*np.sin(np.pi*tt)**2,35000*np.sin(2*np.pi*tt)*np.sin(np.pi*tt),90000*np.sin(4*np.pi*tt)*np.sin(np.pi*tt)]).tolist()
    s=['*Heading','Idealized continuum two-bolt preloaded contact bridge; N mm MPa','*Preprint, echo=NO, model=NO, history=NO, contact=NO','*Node']
    s += [f'{n}, {x:.12g}, {y:.12g}, {z:.12g}' for n,(x,y,z) in nodes.items()]
    s+=['*Element, type=C3D8I, elset=SOLID']+[str(e)+', '+', '.join(map(str,elems[e]))for e in range(1,nsolid+1)]
    s+=['*Element, type=B31, elset=BOLTS']+[str(e)+', '+', '.join(map(str,elems[e]))for e in range(nsolid+1,eid+1)]
    def elset(name,ids):
        s.append('*Elset, elset='+name)
        for i in range(0,len(ids),16):s.append(', '.join(map(str,ids[i:i+16])))
    def nset(name,ids):
        s.append('*Nset, nset='+name)
        for i in range(0,len(ids),16):s.append(', '.join(map(str,ids[i:i+16])))
    elset('UPPER',plate['UPPER']);elset('LOWER',plate['LOWER']);nset('BASE',bottom);nset('PROBES',[p['node']for p in probes]);nset('PRETNODES',[b['pretension_node']for b in bolt])
    nset('UPPER_NODES',sorted(uppernodes));nset('LOWER_NODES',sorted(lowernodes))
    s+=['*Surface, type=ELEMENT, name=CONTACT_UP']+[f'{e}, S1'for e in topfacets]
    s+=['*Surface, type=ELEMENT, name=CONTACT_LOW']+[f'{e}, S2'for e in botfacets]
    for i,b in enumerate(bolt,1):
        elset('BOLT'+str(i),b['elements'])
        for part,ref,face in [('UPPER',b['nodes'][-1],'S2'),('LOWER',b['nodes'][0],'S1')]:
            surf=f'WASHER_{part}_{i}'
            s+=['*Surface, type=ELEMENT, name='+surf]+[f'{e}, {face}'for e in b['washers'][part]]
            s += [f'*Coupling, constraint name=COUP_{part}_{i}, ref node={ref}, surface={surf}','*Distributing, coupling=CONTINUUM, rotational coupling=CONTINUUM','1, 6']
        s += [f'*Pre-tension Section, element={b["elements"][1]}, node={b["pretension_node"]}','0., 0., 1.']
    s+=['*Material, name=STEEL','*Elastic','210000., 0.3','*Solid Section, elset=SOLID, material=STEEL',',','*Beam Section, elset=BOLTS, material=STEEL, section=CIRC','3.','1., 0., 0.','*Surface Interaction, name=FRICTIONLESS','*Surface Behavior, pressure-overclosure=HARD','*Contact Pair, interaction=FRICTIONLESS, type=SURFACE TO SURFACE','CONTACT_UP, CONTACT_LOW','*Boundary','BASE, 1, 3']
    
    a=next(n for n in uppernodes if nodes[n]==(-32.,-16.,0.));b=next(n for n in uppernodes if nodes[n]==(32.,-16.,0.))
    s += [f'{a}, 1, 2',f'{b}, 2, 2']
    def outputs():
        s.extend(['*Restart, write, frequency=0','*Output, field, frequency=999999','*Node Output','U, RF','*Element Output, elset=SOLID','S, E','*Element Output, elset=BOLTS','SF, SM, S, E','*Contact Output','CSTRESS, CDISP, CSTATUS, CFORCE','*Output, history, frequency=1','*Energy Output','ALLIE, ALLSE, ALLAE, ALLSD, ALLFD, ALLWK, ALLCCE, ALLCCDW, ALLCCSD, ETOTAL','*End Step'])
    for step,p in [('Seat',10.),('Pretension',4000.)]:
        s += [f'*Step, name={step}, nlgeom=YES, inc=200','*Static','0.1, 1., 1e-8, 0.25','*Cload, op=NEW']+[f'{b["pretension_node"]}, 1, {p}'for b in bolt];outputs()
    s += ['*Step, name=Lock, nlgeom=YES, inc=200','*Static','0.25, 1., 1e-8, 0.5','*Boundary, fixed','PRETNODES, 1, 1','*Cload, op=NEW'];outputs()
    for idx,q in enumerate(Q):
        s += [f'*Step, name=Path_{idx:03}, nlgeom=YES, inc=200','*Static','0.25, 1., 1e-8, 0.25','*Cload, op=NEW']
        s += [f'{n}, 3, {v:.14g}'for n,v in zip(ns,forces(q))if abs(v)>1e-11];outputs()
    inp=out/'bridge.inp';inp.write_text('\n'.join(s)+'\n',encoding='ascii')
    rec={'name':name,'mode':mode,'units':'N mm MPa','h_mm':h,'nodes':len(nodes),'solid_elements':nsolid,'beam_elements':eid-nsolid,'element_type':'C3D8I','steel_E_MPa':210000,'nu':.3,'bolt_radius_mm':3,'pretension_N_each':4000,'geometry_mm':[64,32,8,8],'square_clearance_hole_side_mm':8,'washer_outer_square_side_mm':16,'bolts':bolt,'probes':probes,'loads':Q,'t':tt.tolist(),'load_node_labels':ns,'load_basis':basis.tolist(),'load_tributary_area':area.tolist(),'input_sha256':hashlib.sha256(inp.read_bytes()).hexdigest(),'scope':'New idealized continuum contact model, not reproduction or physical validation of original annular P3. Beam section stress is not thread-root stress. Fixed material response is averaged element-nodal S11 in upper solid plate.'}
    dump(out/'model_manifest.json',rec)
    with (out/'path.csv').open('w',newline='')as f:
        w=csv.writer(f);w.writerow(['index','t','Fz_N','Mx_Nmm','My_Nmm']);w.writerows([[i,t,*q]for i,(t,q)in enumerate(zip(tt,Q))])
    print(json.dumps({k:rec[k]for k in ['name','nodes','solid_elements','beam_elements','input_sha256']},indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--h',type=float,default=4);p.add_argument('--name',default='probe_h4');p.add_argument('--mode',choices=['probe','formal'],default='probe');p.add_argument('--endpoints',type=int,default=65);a=p.parse_args();model(a.h,a.name,a.mode,a.endpoints)
