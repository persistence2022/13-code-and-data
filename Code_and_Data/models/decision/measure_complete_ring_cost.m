function measure_complete_ring_cost(codeRoot,out)
addpath(fullfile(codeRoot,'models','decision'),fullfile(codeRoot,'models','decision','dependencies'));
maxNumCompThreads(2);
if ~isfolder(out),mkdir(out);end
cfg=jsondecode(fileread(fullfile(codeRoot,'model_data','decision','algorithm.json')));
suite=jsondecode(fileread(fullfile(codeRoot,'model_data','decision','study_inputs.json')));
policies={'uniform','residual','goal'};alphas=[0,0,cfg.selected_alpha];
first=suite.groups(1);if iscell(suite.groups),first=suite.groups{1};end
U=solve_ring_equilibrium(first.operator,first.training_Q);
maps=fit_maps(first.training_Q,U,cfg,ones(1,8));
for k=1:3,run_deployable_policy(first.operator,maps,first.paths(1).Q,cfg,policies{k},alphas(k));end
direct_result(first.operator,first.paths(1).Q,cfg);
rows=cell(0,1);offline=cell(0,1);row=0;orow=0;
for rep=1:3
 for op=1:numel(suite.groups)
  g=suite.groups(op);if iscell(suite.groups),g=suite.groups{op};end
  model=g.operator;t=tic;U=solve_ring_equilibrium(model,g.training_Q);training=toc(t);
  t=tic;maps=fit_maps(g.training_Q,U,cfg,ones(1,8));fitting=toc(t);
  orow=orow+1;offline{orow,1}=struct('repeat',rep,'operator',string(model.operator_id),'calibration_solves',27,'calibration_seconds',training,'fitting_seconds',fitting);
  for p=1:numel(g.paths)
   path=g.paths(p);results=cell(1,4);order=circshift(1:4,[0,mod(rep+op+p-3,4)]);
   for method=order
    if method==4,results{4}=direct_result(model,path.Q,cfg);
    else,results{method}=run_deployable_policy(model,maps,path.Q,cfg,policies{method},alphas(method));end
   end
   ref=results{4};
   for method=1:4
    r=results{method};row=row+1;
    if method==4
     name='direct';queries=32;residuals=33;prediction=0;score=0;interp=0;accepted=all(ref.width<=[.1,.1])&&all(ref.loss<=[.05,.05]);D=r.D;L=r.lower;H=r.upper;selected=r.selected;
    else
     name=policies{method};queries=r.queries;residuals=r.residual_states;prediction=r.prediction_seconds;score=r.score_seconds;interp=r.interpolation_seconds;accepted=r.accepted;D=r.current.D;L=r.current.bounds.hybrid_lower;H=r.current.bounds.hybrid_upper;selected=r.current.selected_point;
    end
    maximum=max(ref.D,[],1);loss=zeros(1,2);for j=1:2,loss(j)=max(0,1-ref.D(selected(j),j)/maximum(j));end
    tol=cfg.numeric_comparison_tolerance*max(1,maximum);
    violations=sum(ref.D<L-tol|ref.D>H+tol,'all');
    rows{row,1}=struct('repeat',rep,'operator',string(model.operator_id),'path',string(path.id),'method',string(name),'unique_queries',queries,'residual_states',residuals,'online_seconds',r.online_seconds,'solve_seconds',r.query_seconds,'residual_seconds',r.residual_seconds,'rainflow_seconds',r.rainflow_seconds,'certificate_seconds',r.certificate_seconds,'prediction_seconds',prediction,'allocation_seconds',score,'correction_seconds',interp,'m5_reference_maximum',maximum(2),'m5_prediction_maximum',max(D(:,2)),'m5_actual_location_loss',loss(2),'interval_violations',violations,'joint_accepted',accepted);
   end
  end
  fprintf('COMPLETE_COST repeat=%d operator=%s paths=%d\n',rep,model.operator_id,numel(g.paths));
  writetable(struct2table(vertcat(rows{:})),fullfile(out,'complete_cost_paths.csv'));
  writetable(struct2table(vertcat(offline{:})),fullfile(out,'complete_cost_calibration.csv'));
 end
end
environment=struct('matlab_release',version('-release'),'matlab_version',version,'computer',computer,'threads',maxNumCompThreads,'repeats',3,'warmup_paths_per_policy',1,'clock','tic and toc wall seconds','direct_scope','32 distinct equilibria, stress recovery, both exponents, residual stress bounds and the same certificate construction');
fid=fopen(fullfile(out,'complete_cost_environment.json'),'w');fprintf(fid,'%s',jsonencode(environment,'PrettyPrint',true));fclose(fid);
end
function r=direct_result(model,Q,cfg)
t0=tic;t=tic;U=solve_ring_equilibrium(model,Q(1:end-1,:));U=[U;U(1,:)];solves=toc(t);
c=current_certificate(model,Q,U,cfg);
r=struct('online_seconds',toc(t0),'query_seconds',solves,'residual_seconds',c.residual_seconds,'rainflow_seconds',c.rainflow_seconds,'certificate_seconds',c.certificate_seconds,'D',c.D,'lower',c.bounds.hybrid_lower,'upper',c.bounds.hybrid_upper,'width',c.width,'loss',c.regret,'selected',c.selected_point);
end
