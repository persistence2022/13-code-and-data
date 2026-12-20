function run_decision_model(dataRoot,out,cacheKey)
here=fileparts(mfilename('fullpath'));addpath(here,fullfile(here,'dependencies'));validate_decision_contract(dataRoot);maxNumCompThreads(2);if ~isfolder(out),mkdir(out);end
cfg=jsondecode(fileread(fullfile(dataRoot,'algorithm.json')));suite=jsondecode(fileread(fullfile(dataRoot,'study_inputs.json')));policies={'uniform','residual','goal'};alphas=[0,0,cfg.selected_alpha];rows=struct([]);trainingRows=struct([]);start=tic;total=0;groupLimit=numel(suite.groups);pathLimit=12;
for op=1:groupLimit
    group=item(suite.groups,op);model=group.operator;
    trainingFile=fullfile(out,[model.operator_id '_training.mat']);
    if isfile(trainingFile)
        savedTraining=load(trainingFile);assert(strcmp(savedTraining.cacheKey,cacheKey),'Stale training cache');Utrain=savedTraining.Utrain;maps=savedTraining.maps;trainingSeconds=savedTraining.trainingSeconds;fitSeconds=savedTraining.fitSeconds;
    else
        t=tic;Utrain=solve_ring_equilibrium(model,group.training_Q);trainingSeconds=toc(t);
        t=tic;maps=fit_maps(group.training_Q,Utrain,cfg,ones(1,8));fitSeconds=toc(t);
        temporary=[tempname(out),'.mat'];save(temporary,'model','maps','Utrain','group','cacheKey','trainingSeconds','fitSeconds');movefile(temporary,trainingFile,'f');
    end
    trainRow=struct('operator_id',model.operator_id,'training_solves',27,'training_seconds',trainingSeconds,'fit_seconds',fitSeconds,'lambda',maps.lambda);
    if op==1,trainingRows=trainRow;else,trainingRows(op)=trainRow;end
    for p=1:pathLimit
        path=group.paths(p);file=fullfile(out,[path.id '.mat']);
        if isfile(file)
            saved=load(file,'caseRows','cacheKey','results','Uref','Dref');assert(strcmp(saved.cacheKey,cacheKey),'Stale cache');caseRows=saved.caseRows;results=saved.results;Uref=saved.Uref;Dref=saved.Dref;
        else
            results=cell(numel(policies),1);
            for k=1:numel(policies),results{k}=run_deployable_policy(model,maps,path.Q,cfg,policies{k},alphas(k));end
            t=tic;Uref=solve_ring_equilibrium(model,path.Q(1:32,:));Uref=[Uref;Uref(1,:)];Sref=Uref*model.C'+model.S0';Dref=count_current_demand(Sref,cfg.demand_reference_MPa);baselineSeconds=toc(t);
            Eref=ring_residual_bounds(model,path.Q,Uref);caseRows=struct([]);
            masks=Uref<model.gap';contactCounts=sum(masks,2);
            for k=1:numel(results)
                a=results{k};cur=a.current;Dmax=max(Dref,[],1);actualRegret=zeros(1,2);
                for m=1:2,if Dmax(m)>0,actualRegret(m)=max(0,1-Dref(cur.selected_point(m),m)/Dmax(m));end,end
                tol=cfg.numeric_comparison_tolerance*max(1,Dmax);
                violations=sum(Dref<cur.bounds.hybrid_lower-tol | Dref>cur.bounds.hybrid_upper+tol,1);
                stressViolation=sum(abs(cur.S-Sref)>cur.E+Eref+cfg.numeric_guard_MPa,'all');
                if Dmax(2)>0,abslog=abs(log(max(cur.D(:,2))/Dmax(2)));else,abslog=0;end
                caseRow=struct('operator_id',model.operator_id,'path_id',path.id,'design_cell',path.cell,'policy',policies{k},'alpha',alphas(k),...
                    'queries',a.queries,'checkpoints',a.checkpoints,'residual_states',a.residual_states,'full_fallback',a.full_fallback,...
                    'm5_Dmax_reference',Dmax(2),'m5_Dmax_prediction',max(cur.D(:,2)),'m5_absolute_log_error',abslog,...
                    'm5_Dmax_lower',cur.Lmax(2),'m5_Dmax_upper',cur.Umax(2),'m5_width',cur.width(2),'m5_regret_upper',cur.regret(2),...
                    'm5_actual_regret',actualRegret(2),'m5_demand_interval_violations',violations(2),'stress_bound_violations',stressViolation,...
                    'm3_actual_regret',actualRegret(1),'m3_width',cur.width(1),'m3_regret_upper',cur.regret(1),'m3_interval_violations',violations(1),...
                    'online_seconds',a.online_seconds,'query_seconds',a.query_seconds,'residual_seconds',a.residual_seconds,...
                    'rainflow_seconds',a.rainflow_seconds,'certificate_seconds',a.certificate_seconds,'score_seconds',a.score_seconds,...
                    'interpolation_seconds',a.interpolation_seconds,'baseline_seconds',baselineSeconds,'accepted',a.accepted,...
                    'minimum_contacts',min(contactCounts),'maximum_contacts',max(contactCounts),'distinct_contact_masks',size(unique(masks,'rows'),1));
                if k==1,caseRows=caseRow;else,caseRows(k)=caseRow;end
            end
            temporary=[tempname(out),'.mat'];save(temporary,'caseRows','results','Uref','Sref','Dref','Eref','path','model','cacheKey','-v7.3');movefile(temporary,file,'f');
        end
        writejson(strrep(file,'.mat','.json'),struct('cache_key',cacheKey,'rows',caseRows));
        export_case_response(strrep(file,'.mat','_response.json'),results,Uref,Dref,cacheKey,path.id);
        if isempty(rows),rows=caseRows;else,rows=[rows,caseRows];end
        total=total+1;fprintf('CASE %d %s QUERIES %s\n',total,path.id,mat2str([caseRows.queries]));
        writetable(struct2table(rows),fullfile(out,'path_metrics.csv'));
    end
end
writetable(struct2table(trainingRows),fullfile(out,'training_metrics.csv'));
end
function export_case_response(file,results,Uref,Dref,key,id)
policies=cell(numel(results),1);
for i=1:numel(results)
    a=results{i};c=a.current;
    policies{i}=struct('policy',a.policy,'alpha',a.alpha,'U',a.U,'eta',c.eta,'Dhat',c.D,...
        'lower',c.bounds.hybrid_lower,'upper',c.bounds.hybrid_upper,'selected_point',c.selected_point,...
        'selected_indices',a.selected_indices,'history',a.history);
end
writejson(file,struct('cache_key',key,'path_id',id,'reference_U',Uref,'reference_D',Dref,'policies',{policies}));
end
function v=item(s,i),if iscell(s),v=s{i};else,v=s(i);end,end
function writejson(p,v),f=fopen(p,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fwrite(f,jsonencode(v,'PrettyPrint',true),'char');end
function h=filehash(path)
fid=fopen(path,'r');assert(fid>0);c=onCleanup(@()fclose(fid));bytes=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
