function run_mechanism_model(dataRoot,out,cacheKey)
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'code'),fullfile(here,'dependencies'));maxNumCompThreads(2);
if ~isfolder(fullfile(out,'results')),mkdir(fullfile(out,'results'));end
if ~isfolder(fullfile(out,'cases')),mkdir(fullfile(out,'cases'));end
study=jsondecode(fileread(fullfile(dataRoot,'operators.json')));inputs=jsondecode(fileread(fullfile(dataRoot,'cases.json')));options=mechanism_options;
for ci=1:numel(inputs.cases)
    info=inputs.cases(ci);file=fullfile(out,'results',[info.case_id,'.mat']);
    if isfile(file),s=load(file,'cacheKey');assert(strcmp(s.cacheKey,cacheKey),'Stale numerical cache.');continue;end
    model=study.groups(info.operator_index).operator;
    if info.preload_factor~=1,model.p=model.p*info.preload_factor;model.gap=model.p./model.kc;model.S0=model.S0*info.preload_factor;end
    result=analyze_mechanism_case(model,info.Q,info,options);save(file,'result','cacheKey','-v7');fprintf('CASE %s\n',info.case_id);
end
files=dir(fullfile(out,'results','*.mat'));
for fi=1:numel(files)
    s=load(fullfile(files(fi).folder,files(fi).name),'result');r=s.result;a=[r.contact.events;(r.contact.events(1:end-1)+r.contact.events(2:end))/2];
    for mi=1:numel(r.envelopes),e=r.envelopes{mi};a=[a;e(:,1);e(:,2);mean(e(:,1:2),2)];end
    [a,~]=cluster_events(a,r.options.amplitude_limits,r.options.event_tolerance);samples=struct('amplitude',{},'U',{},'D3',{},'D5',{});
    for k=1:numel(a),c=find(a(k)<=r.contact.events(2:end),1);if isempty(c),c=numel(r.contact.events)-1;end;U=r.contact.U0(:,:,c)+a(k)*r.contact.U1(:,:,c);samples(k)=struct('amplitude',a(k),'U',U,'D3',material_demand_at(r.materials,a(k),3,r.options.demand_scale),'D5',material_demand_at(r.materials,a(k),5,r.options.demand_scale));end
    roots=struct('amplitude',{},'m',{},'point_left',{},'point_right',{},'interval',{},'difference_coefficients',{});
    for mi=1:numel(r.strict_identity_events)
        events=r.strict_identity_events{mi};m=r.options.exponents(mi);
        for k=1:size(events,1),at=events(k,1);p=events(k,2);q=events(k,3);[~,idx]=material_demand_at(r.materials,at,m,r.options.demand_scale);left=r.materials{p}(idx(p));right=r.materials{q}(idx(q));interval=[max(left.left,right.left),min(left.right,right.right)];difference=demand_polynomial(left.cycles,interval,m,r.options.demand_scale)-demand_polynomial(right.cycles,interval,m,r.options.demand_scale);roots(end+1)=struct('amplitude',at,'m',m,'point_left',p,'point_right',q,'interval',interval,'difference_coefficients',difference);end
    end
    data=struct('case_id',r.case_info.case_id,'model',r.model,'Q',r.Q,'demand_scale',r.options.demand_scale,'samples',samples,'strict_roots',roots,'first_release',r.first_release);fid=fopen(fullfile(out,'cases',[r.case_info.case_id,'.json']),'w','n','UTF-8');fwrite(fid,jsonencode(data),'char');fclose(fid);
end
end
