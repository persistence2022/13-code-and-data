function prepare_phase_figures(root)
codeRoot=fileparts(mfilename('fullpath'));if nargin<1,root=codeRoot;end;addpath(fullfile(codeRoot,'code'));
inp=jsondecode(fileread(fullfile(root,'inputs','phase_amplitude_inputs.json')));maps=struct([]);stats=struct([]);worst=0;checks=0;examples=struct([]);
for oi=1:2
 model=inp.operators(oi);ph=inp.phase_degrees(:)';a=inp.amplitude(:);na=numel(a);np=numel(ph);
 D3=zeros(na,np);D5=D3;closed3=D3;closed5=D3;bolt3=D3;bolt5=D3;point3=D3;point5=D3;release=D3;regret=D3;crossloss=D3;different=false(na,np);ac=zeros(1,np);
 for pi=1:np
  z=load(fullfile(root,'results','full',sprintf('%s_phase%03d.mat',model.operator_id,ph(pi))),'record');r=z.record;
  D3(:,pi)=r.Dmax(:,1);D5(:,pi)=r.Dmax(:,2);closed3(:,pi)=r.closed_Dmax(:,1);closed5(:,pi)=r.closed_Dmax(:,2);bolt3(:,pi)=r.bolt(:,1);bolt5(:,pi)=r.bolt(:,2);point3(:,pi)=r.point(:,1);point5(:,pi)=r.point(:,2);release(:,pi)=r.released_fraction;regret(:,pi)=r.closed_selected_regret(:,2);different(:,pi)=r.exponent_controlling_sets_disjoint;ac(pi)=r.first_release;
  for ai=1:na
   crossloss(ai,pi)=max(0,1-r.D(r.point(ai,1),2,ai)/r.Dmax(ai,2));
   S=r.U(:,:,ai)*model.C';R=(max(S)-min(S))';D=r.D(:,:,ai);W=16;
   for mi=1:2
    m=inp.exponents(mi);p=D(:,mi).^(1/m);scale=inp.reference_stress_MPa;
    for ee=1:5
     if ee==1,e=zeros(384,1);elseif ee==2,e=ones(384,1)*1e-8;else,levels=[.001,.1,1];e=R*levels(ee-2);end
     b=2*W^(1/m)*e/scale;Lr=max(0,p-b).^m;Ur=(p+b).^m;
     B=zeros(384,1);for k=1:m,B=B+W*nchoosek(m,k)*(R/scale).^(m-k).*(2*e/scale).^k;end
     Li=max(0,D(:,mi)-B);Ui=D(:,mi)+B;v=max([Li-Lr,Ur-Ui],[],2)./max(1,Ui);worst=max(worst,max(v));checks=checks+numel(v);
    end
   end
  end
 end
 ratio=D5./closed5;[mn,kmin]=min(ratio,[],'all','linear');[mx,kmax]=max(ratio,[],'all','linear');[amin,pmin]=ind2sub(size(ratio),kmin);[amax,pmax]=ind2sub(size(ratio),kmax);
 below=ratio<1-1e-10;[ii,jj]=find(below);rows=[ph(jj)',a(ii),D5(below),closed5(below),ratio(below)];
 T=array2table(rows,'VariableNames',{'phase_degrees','amplitude','unilateral_D5max','closed_D5max','ratio'});writetable(T,fullfile(root,'results',[model.operator_id,'_demand_suppression_cells.csv']));
 summary=struct('operator_id',model.operator_id,'unique_grid_cells',numel(ratio),'ratio_below_one_count_tolerance_1e_10',nnz(below),'ratio_below_one_count_raw',nnz(ratio<1),'minimum_ratio',mn,'minimum_at',struct('phase_degrees',ph(pmin),'amplitude',a(amin),'unilateral_D5max',D5(kmin),'closed_D5max',closed5(kmin)),'maximum_ratio',mx,'maximum_at',struct('phase_degrees',ph(pmax),'amplitude',a(amax),'unilateral_D5max',D5(kmax),'closed_D5max',closed5(kmax)),'maximum_closed_selected_regret',max(regret,[],'all'),'maximum_cross_exponent_regret',max(crossloss,[],'all'),'different_exponent_controller_count',nnz(different),'first_release_min',min(ac),'first_release_max',max(ac));
 map=struct('operator_id',model.operator_id,'phase_degrees',[ph,360],'amplitude',a,'first_release',[ac,ac(1)],'D3max',[D3,D3(:,1)],'D5max',[D5,D5(:,1)],'closed_D3max',[closed3,closed3(:,1)],'closed_D5max',[closed5,closed5(:,1)],'bolt3',[bolt3,bolt3(:,1)],'bolt5',[bolt5,bolt5(:,1)],'point3',[point3,point3(:,1)],'point5',[point5,point5(:,1)],'released_fraction',[release,release(:,1)],'closed_selected_regret5',[regret,regret(:,1)],'m3_selected_m5_regret',[crossloss,crossloss(:,1)],'different_exponent_controllers',[different,different(:,1)]);
 if isempty(maps),maps=map;stats=summary;else,maps(end+1)=map;stats(end+1)=summary;end
 z=load(fullfile(root,'results','full',sprintf('%s_phase%03d.mat',model.operator_id,ph(pmin))),'record');r=z.record;j=r.point(amin,2);v=(model.K+diag(model.kc))\(model.B*r.Q');
 su=r.U(:,:,amin)*model.C(j,:)'+model.S0(j);sc=a(amin)*v'*model.C(j,:)'+model.S0(j);rfu=rainflow(su);rfc=rainflow(sc);
 example=struct('operator_id',model.operator_id,'selection_rule','Minimum global D5max ratio among all prescribed grid cells, result-informed mechanistic illustration','phase_degrees',ph(pmin),'amplitude',a(amin),'material_id',j,'material_identity',model.identity(j,:),'time',inp.time,'unilateral_stress_MPa',su,'closed_stress_MPa',sc,'unilateral_rainflow_count_range',rfu(:,1:2),'closed_rainflow_count_range',rfc(:,1:2),'global_ratio',mn,'same_material_D5_unilateral',r.D(j,2,amin),'same_material_D5_closed',a(amin)^5*r.Dclosed_unit(j,2));
 if isempty(examples),examples=example;else,examples(end+1)=example;end
end
assert(worst<1e-10);
writejson(fullfile(root,'figures','phase_maps_data.json'),struct('maps',maps,'summary',stats,'display_rule',inp.display_rule,'evidence_role',inp.evidence_role));writejson(fullfile(root,'figures','suppression_examples.json'),examples);
writejson(fullfile(root,'results','phase_maps_summary.json'),stats);writejson(fullfile(root,'checks','phase_dominance_checks.json'),struct('point_exponent_epsilon_checks',checks,'epsilon_values','0, 1e-8 MPa, .001R, .1R, R','maximum_positive_scaled_containment_residual',worst,'status','PASS','interpretation','Analytic interval comparison at actual exact grid histories, using prescribed hypothetical stress-error radii; not surrogate-performance measurements'));
end
function writejson(path,obj)
f=fopen(path,'w');fwrite(f,jsonencode(obj,PrettyPrint=true));fclose(f);
end
