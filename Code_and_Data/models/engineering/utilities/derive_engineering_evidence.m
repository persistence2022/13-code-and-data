function derive_engineering_evidence(root)
if nargin<1,root=fullfile(fileparts(fileparts(mfilename('fullpath'))),'physics_corrected');end
addpath(root);out=fullfile(root,'results');o=load(fullfile(out,'finite_element_operators.mat'));cfg=jsondecode(fileread(fullfile(root,'engineering_protocol.json')));train=load(fullfile(out,'training.mat'));factor=decomposition(o.K,'chol');beta=sqrt(sum(o.C.*(factor\o.C')',2));contact=find(sum(o.G,1));contact=contact(:);masks=o.G;
pre=zeros(size(o.K,1),1);
for step=1:50,active=o.G*pre<0;next=(o.K+o.G(active,:)'*diag(o.kc(active))*o.G(active,:))\o.fpre;if norm(next-pre,Inf)<1e-12,pre=next;break;end;pre=next;end
boltRows=find(o.observations(:,3)==2);boltForce=cfg.bolt_preload_N+o.C(boltRows,:)*pre*cfg.bolt_area_mm2;foundation=-o.kc.*min(o.G*pre,0);residual=o.K*pre+o.G'*(o.kc.*min(o.G*pre,0))-o.fpre;
preload=struct('equivalent_initial_force_per_bolt_N',cfg.bolt_preload_N,'equivalent_initial_extension_mm',cfg.bolt_preload_N/cfg.bolt_stiffness_N_per_mm,'initial_bolt_tension_N',boltForce,'initial_bolt_stress_MPa',boltForce/cfg.bolt_area_mm2,'initial_foundation_resultant_N',sum(foundation),'initial_vertical_balance_error_N',sum(foundation)-sum(boltForce),'initial_maximum_force_residual_N',max(abs(residual)),'initial_active_contacts',sum(active));writejson(fullfile(out,'preload_balance.json'),preload);
rows=struct([]);files=dir(fullfile(out,'policy_*_2_goal.mat'));
for i=1:numel(files)
    token=regexp(files(i).name,'^policy_(.*)_(\d+)_2_goal.mat$','tokens','once');path=token{1};N=str2double(token{2});d=load(fullfile(out,files(i).name));a=d.answer;h=load(fullfile(out,sprintf('history_%s_%d.mat',path,N)));U=a.Ubase;raw=predict_map(train.maps,h.Q,'load_hinge');referenceMask=h.Uref*o.G'<0;rawMask=raw*o.G'<0;predictedMask=U*o.G'<0;
    if numel(a.selected_indices)>1,indices=a.selected_indices(1:end-1);U(indices,:)=h.Uref(indices,:);end;U(end,:)=U(1,:);R=U*o.K+min(U*o.G',0).*o.kc'*o.G-h.Q*o.B'-o.fpre';eta=sqrt(max(sum(R.*(factor\R')',2),0));S=U*o.C';E=eta*beta';snap=a.history(end-1);row=struct('path',path,'endpoints',N,'queries',a.queries,'penultimate_budget',snap.budget,'penultimate_width_m5',snap.width(2),'penultimate_loss_bound_m5',snap.loss(2),'penultimate_maximum_eta',max(eta),'penultimate_maximum_force_residual_N',max(abs(R),[],'all'),'penultimate_maximum_stress_error_MPa',max(abs(S-h.Sref),[],'all'),'penultimate_maximum_stress_bound_MPa',max(E,[],'all'),'penultimate_contact_mask_mismatches',sum((U*o.G'<0)~=referenceMask,'all'),'initial_raw_contact_mask_mismatches',sum(rawMask~=referenceMask,'all'),'initial_corrected_contact_mask_mismatches',sum(predictedMask~=referenceMask,'all'),'initial_preload_contact_mask_mismatches',sum(repmat((o.G*pre<0)',N,1)~=referenceMask,'all'),'contact_state_pairs',numel(referenceMask),'last_queried_index',a.selected_indices(end));if isempty(rows),rows=row;else,rows(end+1)=row;end
end
writetable(struct2table(rows),fullfile(out,'stopping_mechanism.csv'));
a=load(fullfile(out,'mesh_solutions.mat'));rows=struct([]);materialRows=struct([]);
for p=1:3
    fine=a.solutions{3,p};[fineMax,fineIndex]=max(fine.D(:,2));
    for mesh=1:3
        s=a.solutions{mesh,p};[value,index]=max(s.D(:,2));row=struct('path',cfg.path_ids{p},'nx',cfg.mesh_comparison_elements(mesh,1),'ny',cfg.mesh_comparison_elements(mesh,2),'Dmax_m5',value,'governing_site',index,'governing_x_mm',o.observations(index,1),'governing_y_mm',o.observations(index,2),'governing_kind',o.observations(index,3),'finest_governing_site',fineIndex,'finest_governing_x_mm',o.observations(fineIndex,1),'finest_governing_y_mm',o.observations(fineIndex,2),'finest_governing_kind',o.observations(fineIndex,3),'finest_demand_retention_of_selected_site',fine.D(index,2)/fineMax,'Dmax_relative_difference_from_finest',abs(value/fineMax-1));if isempty(rows),rows=row;else,rows(end+1)=row;end
        for j=1:95,m=struct('path',cfg.path_ids{p},'nx',cfg.mesh_comparison_elements(mesh,1),'ny',cfg.mesh_comparison_elements(mesh,2),'site',j,'x_mm',o.observations(j,1),'y_mm',o.observations(j,2),'kind',o.observations(j,3),'D3',s.D(j,1),'D5',s.D(j,2),'stress_range_MPa',max(s.S(:,j))-min(s.S(:,j)));if isempty(materialRows),materialRows=m;else,materialRows(end+1)=m;end;end
    end
end
writetable(struct2table(rows),fullfile(out,'mesh_controller_retention.csv'));writetable(struct2table(materialRows),fullfile(out,'mesh_material_demands.csv'));
end
function writejson(file,value)
f=fopen(file,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fwrite(f,jsonencode(value,'PrettyPrint',true),'char');
end
