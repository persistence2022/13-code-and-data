function export_engineering_json(root)
if nargin<1,root=fileparts(fileparts(mfilename('fullpath')));end
out=fullfile(root,'results');a=load(fullfile(out,'finite_element_operators.mat'));names={'K','G','C'};data=struct();
for i=1:numel(names),A=a.(names{i});[r,c,v]=find(A);data.(names{i})=struct('shape',size(A),'row',r,'column',c,'value',v);end
for name={'B','fpre','kc','xy','conn','free','observations'},data.(name{1})=a.(name{1});end
writejson(fullfile(out,'finite_element_operators.json'),data);
files=dir(fullfile(out,'history_*.mat'));
for k=1:numel(files),d=load(fullfile(out,files(k).name));writejson(fullfile(out,strrep(files(k).name,'.mat','.json')),struct('Q',d.Q,'U',d.Uref,'S',d.Sref,'D',d.Dref,'key',d.key));end
files=dir(fullfile(out,'policy_*.mat'));
for k=1:numel(files),d=load(fullfile(out,files(k).name));a=d.answer;c=a.current;writejson(fullfile(out,strrep(files(k).name,'.mat','.json')),struct('policy',a.policy,'queries',a.queries,'selected_indices',a.selected_indices,'history',a.history,'U',a.U,'S',c.S,'D',c.D,'eta',c.eta,'lower',c.bounds.hybrid_lower,'upper',c.bounds.hybrid_upper,'selected_point',c.selected_point,'key',d.key));end
o=load(fullfile(out,'finite_element_operators.mat'));files=dir(fullfile(out,'ablation_*.mat'));
for k=1:numel(files),d=load(fullfile(out,files(k).name));answer=d.answer;c=answer.current;token=regexp(files(k).name,'^ablation_(.*)_(\d+)_(raw|preload_contact|learned_contact).mat$','tokens','once');reference=load(fullfile(out,['history_',token{1},'_',token{2},'.mat']));R=answer.Ubase*o.K+min(answer.Ubase*o.G',0).*o.kc'*o.G-reference.Q*o.B'-o.fpre';eta=sqrt(max(sum(R.*(o.K\R')',2),0));writejson(fullfile(out,strrep(files(k).name,'.mat','.json')),struct('study_history',[token{1},'_',token{2}],'threshold_index',2,'predictor',token{3},'policy',answer.policy,'queries',answer.queries,'selected_indices',answer.selected_indices,'history',answer.history,'U',answer.U,'S',c.S,'D',c.D,'eta',c.eta,'lower',c.bounds.hybrid_lower,'upper',c.bounds.hybrid_upper,'selected_point',c.selected_point,'initial_stress',answer.Ubase*o.C','initial_eta',eta,'initial_contact_mask',answer.Ubase*o.G'<0,'initial_force_residual_maximum_N',max(abs(R),[],2),'key',d.key));end
end
function writejson(file,value)
f=fopen(file,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fwrite(f,jsonencode(value),'char');
end
